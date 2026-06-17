from __future__ import annotations

import hashlib
import json
import os
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.error import URLError
from urllib.parse import urlparse
from urllib.request import urlopen
from datetime import datetime, timezone

import yaml
from jinja2 import Environment, FileSystemLoader


ROOT = Path(__file__).resolve().parents[1]
TEMPLATES = ROOT / "templates"
WIZARD = ROOT / "wizard"
CONFIG_FILE = ROOT / ".dd-config.json"
PARAMETERS_FILE = ROOT / "Webtool" / "config" / "parameters.json"
BUILD_SERVICES = {"r-api", "python-api", "frontend"}

_build_state = {
    "running": False,
    "phase": "idle",
    "config_hash": None,
    "error": None,
    "started_at": None,
    "finished_at": None,
    "duration_seconds": None,
}
_build_lock = threading.Lock()


def read_catalog():
    with open(ROOT / "methods.yml", "r") as f:
        return yaml.safe_load(f)


def unique(values):
    out = []
    seen = set()
    for value in values:
        key = json.dumps(value, sort_keys=True) if isinstance(value, dict) else value
        if key in seen:
            continue
        seen.add(key)
        out.append(value)
    return out


def method_map(catalog):
    return {method["id"]: method for method in catalog["methods"]}


def normalize_selected_methods(catalog, selected):
    aliases = catalog.get("aliases", {})
    return unique([aliases.get(method_id, method_id) for method_id in selected])


def selected_with_requirements(catalog, selected):
    methods = method_map(catalog)
    selected = normalize_selected_methods(catalog, selected)
    resolved = []

    def add(method_id):
        if method_id in resolved:
            return
        if method_id not in methods:
            raise ValueError(f"Unknown method: {method_id}")
        for required in methods[method_id].get("requires", []):
            add(required)
        resolved.append(method_id)

    for method_id in selected:
        add(method_id)

    return resolved


def estimate(catalog, selected):
    base = catalog["base"]
    methods = method_map(catalog)
    total = {
        "image": base.get("image", 0),
        "build_cache": base.get("build_cache", 0),
        "memory": base.get("memory", 0),
        "build_time": base.get("build_time", 0),
    }

    for method_id in selected:
        method_estimate = methods[method_id].get("estimates", {})
        total["image"] += method_estimate.get("image", 0)
        total["build_cache"] += method_estimate.get("build_cache", 0)
        total["build_time"] += method_estimate.get("build_time", 0)
        total["memory"] = max(total["memory"], method_estimate.get("memory", 0))

    return total


def module_name(path):
    if path.startswith("Python/"):
        path = path[len("Python/"):]
    if path.endswith(".py"):
        path = path[:-3]
    return path.replace("/", ".")

def merge_compose_block(base, methods):
    environment = {
        "python-api": {},
        "r-api": {},
        "frontend": {},
    }
    volumes = {
        "python-api": [],
        "r-api": [],
        "frontend": [],
    }

    base_compose = base.get("compose", {})
    for service, values in base_compose.get("environment", {}).items():
        environment.setdefault(service, {}).update(values)
    for service, values in base_compose.get("volumes", {}).items():
        volumes.setdefault(service, []).extend(values)

    for method in methods:
        compose = method.get("compose", {})
        for service, values in compose.get("environment", {}).items():
            environment.setdefault(service, {}).update(values)
        for service, values in compose.get("volumes", {}).items():
            volumes.setdefault(service, []).extend(values)

    return {
        "environment": environment,
        "volumes": {service: unique(values) for service, values in volumes.items()},
    }


def render_environment(values):
    return [f"{key}={value}" for key, value in values.items()]


def build_compose(context):
    tag = f"cfg-{context['config_hash']}"
    compose = context["compose"]

    r_volumes = unique(compose["volumes"].get("r-api", []))
    python_volumes = unique(compose["volumes"].get("python-api", []))
    frontend_volumes = [
        "./Webtool:/usr/share/nginx/html:ro",
        "./nginx.conf:/etc/nginx/conf.d/default.conf:ro",
    ]

    return {
        "services": {
            "r-api": {
                "image": f"digital-dissection-r-api:{tag}",
                "pull_policy": "never",
                "build": {
                    "context": ".",
                    "dockerfile": "Dockerfile.r-api",
                },
                "environment": render_environment(compose["environment"].get("r-api", {})),
                "volumes": r_volumes,
                "ports": ["8000:8000"],
                "restart": "unless-stopped",
            },
            "python-api": {
                "image": f"digital-dissection-python-api:{tag}",
                "pull_policy": "never",
                "build": {
                    "context": ".",
                    "dockerfile": "Dockerfile.python-api",
                },
                "environment": render_environment(compose["environment"].get("python-api", {})),
                "volumes": python_volumes,
                "depends_on": ["r-api"],
                "ports": ["5050:5050"],
                "restart": "unless-stopped",
            },
            "frontend": {
                "image": "nginx:alpine",
                "ports": ["8080:80"],
                "volumes": frontend_volumes,
                "depends_on": ["python-api"],
                "restart": "unless-stopped",
            },
        },
    }

def build_context(catalog, selected):
    base = catalog["base"]
    methods = method_map(catalog)
    selected_methods = [methods[method_id] for method_id in selected]

    python = base["python"]
    r = base["r"]

    python_packages = list(python["packages"])
    python_build_apt = list(python["build_apt"])
    python_runtime_apt = list(python["runtime_apt"])

    r_cran = list(r["packages_cran"])
    r_bioc = []
    r_github = []
    r_python = []
    r_build_apt = list(r["build_apt"])
    r_runtime_apt = list(r["runtime_apt"])

    method_modules = []
    r_method_files = []
    enabled_tabs = list(base.get("ui", {}).get("enabled_tabs", []))
    clustering_options = []
    deconvolution_options = []

    for method in selected_methods:
        deps = method.get("deps", {})
        python_packages += deps.get("python", [])
        python_build_apt += deps.get("apt_build_python", [])
        python_runtime_apt += deps.get("apt_runtime_python", [])

        r_cran += deps.get("r_cran", [])
        r_bioc += deps.get("r_bioc", [])
        r_github += deps.get("r_github", [])
        r_python += deps.get("r_python", [])
        r_build_apt += deps.get("apt_build_r", [])
        r_runtime_apt += deps.get("apt_runtime_r", [])

        for path in method.get("code", {}).get("python", []):
            method_modules.append(module_name(path))
        for path in method.get("code", {}).get("r", []):
            r_method_files.append(Path(path).name)

        ui = method.get("ui", {})
        enabled_tabs += ui.get("enabled_tabs", [])
        clustering_options += ui.get("clustering_options", [])
        deconvolution_options += ui.get("deconvolution_options", [])

    r_required = list(r_cran) + list(r_bioc) + [package["package"] for package in r_github]

    frontend_config = {
        "enabled_methods": selected,
        "enabled_tabs": unique(enabled_tabs),
        "clustering_options": unique(clustering_options),
        "deconvolution_options": unique(deconvolution_options),
    }

    compose = merge_compose_block(base, selected_methods)

    return {
        "selected_methods": selected,
        "config_hash": config_hash(selected),
        "python_version": python.get("version", "3.12"),
        "python_packages": unique(python_packages),
        "python_build_apt": unique(python_build_apt),
        "python_runtime_apt": unique(python_runtime_apt),
        "core_route_modules": ["routes_basic", "routes_qc", "routes_expression"],
        "method_route_modules": unique(method_modules),
        "r_version": r.get("version", "4.4.1"),
        "cran_snapshot": r["cran_snapshot"],
        "bioc_version": "3.19",
        "r_cran_packages": unique(r_cran),
        "r_bioc_packages": unique(r_bioc),
        "r_github_packages": unique(r_github),
        "r_python_packages": unique(r_python),
        "r_required_packages": unique(r_required),
        "r_build_apt": unique(r_build_apt),
        "r_runtime_apt": unique(r_runtime_apt),
        "r_method_files": unique(r_method_files),
        "frontend_config": frontend_config,
        "compose": compose,
        "estimate": estimate(catalog, selected),
    }


def config_hash(selected):
    return hashlib.sha256(",".join(sorted(selected)).encode("utf-8")).hexdigest()[:8]


def render_files(context):
    env = Environment(loader=FileSystemLoader(TEMPLATES), keep_trailing_newline=True)
    files = {
        "requirements.txt": env.get_template("requirements.txt.j2").render(**context),
        "Dockerfile.python-api": env.get_template("Dockerfile.python-api.j2").render(**context),
        "Dockerfile.r-api": env.get_template("Dockerfile.r-api.j2").render(**context),
        "Python/main.py": env.get_template("main.py.j2").render(**context),
        "R/api.R": env.get_template("api.R.j2").render(**context),
        "docker-compose.yml": yaml.safe_dump(build_compose(context), sort_keys=False),
        "Webtool/config.json": json.dumps(context["frontend_config"], indent=2) + "\n",
    }

    for relative_path, content in files.items():
        path = ROOT / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)


def save_json_file(path: Path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    tmp_path.write_text(json.dumps(payload, indent=2) + "\n")
    tmp_path.replace(path)


def write_parameters(parameters):
    save_json_file(PARAMETERS_FILE, parameters or {})


def read_current_config():
    try:
        return json.loads(CONFIG_FILE.read_text())
    except Exception:
        return None


def write_config_marker(context):
    save_json_file(
        CONFIG_FILE,
        {
            "selected_methods": context["selected_methods"],
            "config_hash": context["config_hash"],
            "estimate": context["estimate"],
        },
    )


def now_text():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def log_build_timing(event):
    print(json.dumps(event, sort_keys=True), flush=True)


def build_service(service_name):
    started_at = now_text()
    start = time.perf_counter()

    try:
        subprocess.run(
            ["docker", "compose", "build", "--no-cache", service_name],
            cwd=ROOT,
            check=True,
        )
        status = "ok"
        error = None
    except Exception as exc:
        status = "error"
        error = str(exc)

    finished_at = now_text()
    seconds = round(time.perf_counter() - start, 2)

    event = {
        "event": "dd_build_timing",
        "phase": "service",
        "service": service_name,
        "seconds": seconds,
        "started_at": started_at,
        "finished_at": finished_at,
        "status": status,
    }
    if error:
        event["error"] = error

    log_build_timing(event)

    if error:
        raise RuntimeError(f"{service_name} build failed: {error}")

    return event


def start_build(context):
    with _build_lock:
        if _build_state["running"]:
            return False
        _build_state.update(
            {
                "running": True,
                "phase": "building",
                "config_hash": context["config_hash"],
                "error": None,
                "started_at": now_text(),
                "finished_at": None,
                "duration_seconds": None,
            }
        )
        threading.Thread(target=run_build, args=(context,), daemon=True).start()
        return True


def run_build(context):
    started_at = now_text()
    start = time.perf_counter()
    service_events = []

    try:
        services = ["r-api", "python-api"]

        with ThreadPoolExecutor(max_workers=len(services)) as executor:
            futures = [executor.submit(build_service, service) for service in services]

            for future in as_completed(futures):
                service_events.append(future.result())

        finished_at = now_text()
        seconds = round(time.perf_counter() - start, 2)

        total_event = {
            "event": "dd_build_timing",
            "phase": "total",
            "seconds": seconds,
            "started_at": started_at,
            "finished_at": finished_at,
            "status": "ok",
            "config_hash": context["config_hash"],
            "selected_methods": context["selected_methods"],
            "services": {item["service"]: item["seconds"] for item in service_events},
        }
        log_build_timing(total_event)

        with _build_lock:
            _build_state["running"] = False
            _build_state["phase"] = "done"
            _build_state["finished_at"] = finished_at
            _build_state["duration_seconds"] = seconds
    except Exception as exc:
        finished_at = now_text()
        seconds = round(time.perf_counter() - start, 2)

        error_event = {
            "event": "dd_build_timing",
            "phase": "total",
            "seconds": seconds,
            "started_at": started_at,
            "finished_at": finished_at,
            "status": "error",
            "config_hash": context["config_hash"],
            "selected_methods": context["selected_methods"],
            "error": str(exc),
            "services": {item["service"]: item["seconds"] for item in service_events},
        }
        log_build_timing(error_event)

        with _build_lock:
            _build_state["running"] = False
            _build_state["phase"] = "error"
            _build_state["error"] = str(exc)
            _build_state["finished_at"] = finished_at
            _build_state["duration_seconds"] = seconds


def get_build_state():
    with _build_lock:
        return dict(_build_state)


def wait_for_webtool(url="http://localhost:8080/", timeout=60):
    deadline = time.time() + timeout
    while time.time() < deadline:
        try:
            with urlopen(url, timeout=1) as response:
                if response.status < 500:
                    return True
        except (URLError, OSError):
            pass
        time.sleep(0.5)
    return False


def launch_app():
    result = subprocess.run(
        ["docker", "compose", "ps", "--services", "--filter", "status=running"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    running_services = set(result.stdout.split())
    if BUILD_SERVICES.issubset(running_services):
        return
    subprocess.run(["docker", "compose", "up", "-d", "--force-recreate"], cwd=ROOT, check=True)
    wait_for_webtool()


def shutdown_app():
    threading.Timer(0.1, lambda: os._exit(0)).start()


def docker_image_exists(config_hash_value):
    if not config_hash_value:
        return False
    try:
        result = subprocess.run(
            ["docker", "image", "ls", "-q", f"digital-dissection-r-api:cfg-{config_hash_value}"],
            cwd=ROOT,
            capture_output=True,
            text=True,
        )
        return bool(result.stdout.strip())
    except Exception:
        return False


def get_status():
    current_config = read_current_config()
    has_existing_build = bool(current_config and docker_image_exists(current_config.get("config_hash")))
    return {"has_existing_build": has_existing_build, "current_config": current_config}


def check_config_file(catalog, uploaded_config):
    if not isinstance(uploaded_config, dict):
        raise ValueError("Config must be a JSON object.")
    if uploaded_config.get("schema_version") != 1:
        raise ValueError("Unsupported schema_version.")

    selected = uploaded_config.get("selected_methods", [])
    if not isinstance(selected, list):
        raise ValueError("selected_methods must be a list.")
    selected = normalize_selected_methods(catalog, selected)

    methods = method_map(catalog)
    missing = [method_id for method_id in selected if method_id not in methods]
    aliases = catalog.get("aliases", {})
    available_aliases = {method_id: aliases[method_id] for method_id in missing if method_id in aliases}
    if missing:
        return {"status": "incompatible", "missing": missing, "available_aliases": available_aliases}

    claimed_hash = uploaded_config.get("config_hash")
    computed_hash = config_hash(selected)
    parameters = uploaded_config.get("parameters", {})
    if not isinstance(parameters, dict):
        raise ValueError("parameters must be an object.")

    return {
        "status": "ok",
        "selected_methods": selected,
        "parameters": parameters,
        "claimed_hash": claimed_hash,
        "computed_hash": computed_hash,
        "hash_warning": claimed_hash != computed_hash,
    }

def write_browser_log(lines):
    session_dir = os.environ.get("SESSION_DIR")
    if not session_dir:
        return
    path = Path(session_dir) / "browser.log"
    with path.open("a") as f:
        for line in lines:
            f.write(line + "\n")


def session_dir_display_path():
    session_dir = os.environ.get("SESSION_DIR")
    if not session_dir:
        return None
    session_path = Path(session_dir)
    try:
        return "./" + str(session_path.resolve().relative_to(ROOT.resolve())) + "/"
    except ValueError:
        return str(session_path) + "/"


def get_session_info():
    return {"session_dir": session_dir_display_path()}


def read_parameters():
    try:
        return json.loads(PARAMETERS_FILE.read_text())
    except Exception:
        return {}


def preview_config_import(catalog, uploaded_config):
    validation = check_config_file(catalog, uploaded_config)
    if validation["status"] != "ok":
        return validation

    current_config = read_current_config() or {}
    current_parameters = read_parameters()
    selected = validation["selected_methods"]
    context = build_context(catalog, selected_with_requirements(catalog, selected))
    requires_rebuild = uploaded_config.get("config_hash") != current_config.get("config_hash")

    diff = {
        "methods_added": [method_id for method_id in selected if method_id not in current_config.get("selected_methods", [])],
        "methods_removed": [method_id for method_id in current_config.get("selected_methods", []) if method_id not in selected],
        "parameters_changed": [
            method_id for method_id, values in validation["parameters"].items()
            if current_parameters.get(method_id) != values
        ],
    }

    return {
        "status": "ok",
        "requires_rebuild": requires_rebuild,
        "diff": diff,
        "estimate": context["estimate"] if requires_rebuild else None,
        "hash_warning": validation["hash_warning"],
        "catalog_warning": uploaded_config.get("catalog_version") != catalog.get("project", {}).get("catalog_version"),
    }


class Handler(BaseHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Expose-Headers", "Content-Disposition")
        self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def json_response(self, payload, status=200):
        body = json.dumps(payload, indent=2).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def download_json_response(self, payload, filename):
        body = json.dumps(payload, indent=2).encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def read_json(self):
        length = int(self.headers.get("Content-Length", "0"))
        if length == 0:
            return {}
        return json.loads(self.rfile.read(length).decode("utf-8"))

    def do_OPTIONS(self):
        self.send_response(204)
        self.end_headers()

    def do_GET(self):
        path = urlparse(self.path).path
        if path == "/status":
            self.json_response(get_status())
            return
        if path == "/build-status":
            self.json_response(get_build_state())
            return
        if path == "/session-info":
            self.json_response(get_session_info())
            return
        if path == "/catalog":
            self.json_response(read_catalog())
            return
        if path == "/README.md":
            body = (ROOT / "Webtool" / "README.md").read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", "text/markdown; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        if path in ("/", "/index.html"):
            body = (WIZARD / "index.html").read_bytes()
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        self.send_error(404)

    def do_POST(self):
        path = urlparse(self.path).path
        try:
            catalog = read_catalog()
            payload = self.read_json()

            if path == "/estimate":
                selected = selected_with_requirements(catalog, payload.get("selected_methods", []))
                context = build_context(catalog, selected)
                self.json_response(
                    {
                        "selected_methods": selected,
                        "config_hash": context["config_hash"],
                        "estimate": context["estimate"],
                        "frontend_config": context["frontend_config"],
                    }
                )
                return

            if path == "/build":
                selected = selected_with_requirements(catalog, payload.get("selected_methods", []))
                context = build_context(catalog, selected)
                CONFIG_FILE.unlink(missing_ok=True)
                render_files(context)
                write_config_marker(context)
                write_parameters({})
                if not start_build(context):
                    self.json_response({"error": "Build already running."}, status=409)
                    return
                self.json_response(
                    {
                        "status": "started",
                        "selected_methods": selected,
                        "config_hash": context["config_hash"],
                        "estimate": context["estimate"],
                    }
                )
                return

            if path == "/import":
                self.json_response(preview_config_import(catalog, payload.get("config")))
                return

            if path == "/apply":
                if payload.get("confirmed") is not True:
                    self.json_response({"error": "Apply must be confirmed."}, status=400)
                    return
                uploaded_config = payload.get("config")
                preview = preview_config_import(catalog, uploaded_config)
                if preview["status"] != "ok":
                    self.json_response(preview, status=400)
                    return

                selected = selected_with_requirements(catalog, uploaded_config.get("selected_methods", []))
                context = build_context(catalog, selected)
                rebuilt = preview["requires_rebuild"]
                if rebuilt:
                    render_files(context)
                    write_config_marker(context)
                    if not start_build(context):
                        self.json_response({"error": "Build already running."}, status=409)
                        return
                write_parameters(uploaded_config.get("parameters", {}))
                self.json_response({"status": "ok", "rebuilt": rebuilt, "config_hash": context["config_hash"]})
                return

            if path == "/export":
                current_config = read_current_config()
                if not current_config:
                    self.json_response({"error": "No build config found."}, status=404)
                    return
                today = datetime.now(timezone.utc).strftime("%Y%m%d")
                exported = {
                    "schema_version": 1,
                    "catalog_version": catalog.get("project", {}).get("catalog_version"),
                    "config_hash": current_config.get("config_hash"),
                    "selected_methods": current_config.get("selected_methods", []),
                    "parameters": payload.get("parameters", {}),
                    "exported_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                    "exported_by": "",
                }
                filename = f"dd-config-{current_config.get('config_hash')}-{today}.json"
                self.download_json_response(exported, filename)
                return

            if path == "/browser-log":
                write_browser_log(payload.get("lines", []))
                self.json_response({"status": "ok"})
                return

            if path == "/launch":
                launch_app()
                self.json_response({"status": "ok"})
                return

            if path == "/shutdown":
                shutdown_app()
                self.json_response({"status": "shutting_down"})
                return

            self.send_error(404)
        except Exception as exc:
            self.json_response({"error": str(exc)}, status=400)


if __name__ == "__main__":
    server = ThreadingHTTPServer(("127.0.0.1", 7050), Handler)
    print("Wizard running at http://127.0.0.1:7050")
    server.serve_forever()
