# polix/POLIXStatus.py

from enum import Enum


class ORB_STATUS(Enum):

    INITIALIZED = 0

    BINNED = 1

    DETRENDED = 2

    SUPEREVENTS = 3

    STORED = 4