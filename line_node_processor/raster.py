"""Elevation lookup. Reads only the parts of the raster that the route touches."""
import math
import os
from collections import OrderedDict

import numpy as np
import rasterio
from pyproj import CRS, Transformer
from rasterio.windows import Window

from .data import DataError
from .i18n import tr

TILE = 512
MAX_TILES = 64


class Raster:
    """One band, used by one thread. NoData, masks, scale and offset are honoured."""

    def __init__(self, path, band=1, line_crs=None):
        try:
            self.ds = rasterio.open(path)
        except rasterio.errors.RasterioError as e:
            raise DataError(tr("Could not read {path}: {error}", path=path, error=e)) from e
        if not 1 <= band <= self.ds.count:
            self.ds.close()
            raise DataError(tr("The elevation raster has no band {band}.", band=band))
        self.band, self.name = band, os.path.splitext(os.path.basename(path))[0]
        self.crs = CRS.from_wkt(self.ds.crs.to_wkt()) if self.ds.crs else None
        self.scale, self.offset = self.ds.scales[band - 1], self.ds.offsets[band - 1]
        self._inverse = tuple(~self.ds.transform)[:6]
        self._tiles = OrderedDict()
        self._xform = None
        if self.crs is not None and line_crs is not None and self.crs != line_crs:
            self._xform = Transformer.from_crs(line_crs, self.crs, always_xy=True)

    def close(self):
        self._tiles.clear()
        self.ds.close()

    def _tile(self, tr_, tc):
        key = (tr_, tc)
        if key in self._tiles:
            self._tiles.move_to_end(key)
            return self._tiles[key]
        h, w = min(TILE, self.ds.height - tr_ * TILE), min(TILE, self.ds.width - tc * TILE)
        try:
            a = self.ds.read(self.band, window=Window(tc * TILE, tr_ * TILE, w, h), masked=True)
        except rasterio.errors.RasterioError as e:
            raise DataError(tr("Could not read {path}: {error}", path=self.ds.name, error=e)) from e
        a = np.where(np.ma.getmaskarray(a), np.nan, a.data.astype("float64"))
        self._tiles[key] = a
        if len(self._tiles) > MAX_TILES:
            self._tiles.popitem(last=False)
        return a

    def values(self, points):
        """[(x, y), ...] -> [value or None, ...]"""
        if not points:
            return []
        xs, ys = [p[0] for p in points], [p[1] for p in points]
        if self._xform:
            xs, ys = self._xform.transform(xs, ys)
        ca, cb, c0, ra, rb, r0 = self._inverse
        out = []
        for x, y in zip(xs, ys):
            if not (math.isfinite(x) and math.isfinite(y)):
                out.append(None)
                continue
            c, r = ca * x + cb * y + c0, ra * x + rb * y + r0
            # a point exactly on the outer right or bottom edge belongs to the last cell
            c = self.ds.width - 1 if c == self.ds.width else math.floor(c)
            r = self.ds.height - 1 if r == self.ds.height else math.floor(r)
            if not (0 <= c < self.ds.width and 0 <= r < self.ds.height):
                out.append(None)
                continue
            v = float(self._tile(r // TILE, c // TILE)[r % TILE, c % TILE])
            out.append(v * self.scale + self.offset if math.isfinite(v) else None)
        return out
