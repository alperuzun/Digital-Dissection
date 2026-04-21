from __future__ import annotations

from typing import List, Optional, Tuple

import cv2
import numpy as np

from state import ExtractResult


def polygon_to_mask(points_xy: List[Tuple[int, int]], size_wh: Tuple[int, int]) -> np.ndarray:
    w, h = size_wh
    mask = np.zeros((h, w), dtype=np.uint8)
    if len(points_xy) >= 3:
        cv2.fillPoly(mask, [np.array(points_xy, dtype=np.int32)], 255)
        mask = cv2.GaussianBlur(mask, (3, 3), 0)
    return mask


def extract_region_from_polygon(img_bgra: np.ndarray, points_img_xy: List[Tuple[int, int]]) -> Optional[ExtractResult]:
    if img_bgra is None or img_bgra.ndim != 3 or img_bgra.shape[2] not in (3, 4):
        return None
    if len(points_img_xy) < 3:
        return None
    h, w = img_bgra.shape[:2]
    mask = polygon_to_mask(points_img_xy, (w, h))
    if mask.max() == 0:
        return None
    x, y, bw, bh = cv2.boundingRect(np.array(points_img_xy, dtype=np.int32))
    if bw <= 0 or bh <= 0:
        return None
    mask_c = mask[y : y + bh, x : x + bw]
    img_c = img_bgra[y : y + bh, x : x + bw]
    if img_c.shape[2] == 3:
        b, g, r = cv2.split(img_c)
        rgba = cv2.merge([b, g, r, mask_c])
    else:
        b, g, r, _a = cv2.split(img_c)
        rgba = cv2.merge([b, g, r, mask_c])
    return ExtractResult(cropped_rgba=rgba, bbox=(x, y, bw, bh))

