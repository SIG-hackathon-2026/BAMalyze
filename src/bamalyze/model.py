"""Data models used by BAMalyze."""

from pydantic import BaseModel


class DepthBins(BaseModel):
    """Depth ranges with one entry per bin in each list."""

    start: list[int]
    end: list[int]
    minimum: list[int]
    maximum: list[int]
