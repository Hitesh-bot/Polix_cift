# polix/POLIXEvent.py


class POLIXEvent:

    def __init__(self, raw):

        self.raw = raw

        # -------------------------------------------------
        # RAW EVENT FORMAT
        # -------------------------------------------------

        self.id = raw[0]

        self.triggertime = float(raw[1])

        self.orbit = raw[2]

        self.tbin = float(raw[3])

        self.total_significance = float(raw[4])

        self.band_significance = raw[5]

        self.det_quad = raw[6]

        self.bad_quad = raw[7]

        self.coincidence = int(
            raw[8].strip("[]")
        )

        # -------------------------------------------------
        # WINDOW
        # -------------------------------------------------

        self.gstart = (
            self.triggertime
            - self.tbin / 2
        )

        self.gstop = (
            self.triggertime
            + self.tbin / 2
        )

    # -------------------------------------------------
    # STRING
    # -------------------------------------------------

    def __repr__(self):

        return (
            f"POLIXEvent("
            f"t={self.triggertime:.2f}, "
            f"dt={self.tbin}, "
            f"sigma={self.total_significance:.2f}"
            f")"
        )