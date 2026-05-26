# polix/POLIXSuperEventHandler.py

import numpy as np


class POLIXSuperEventHandler:

    def __init__(self, events):

        self.events = events

        self.superevents = []

    # ---------------------------------------------------------
    # PARSE EVENT
    # ---------------------------------------------------------

    def parse_event(self, event):

        return {

            "id": event[0],

            "time": float(event[1]),

            "orbit": event[2],

            "tbin": float(event[3]),

            "sigma": float(event[4]),

            "band_sigma": event[5],

            "detectors": event[6],

            "bad_detectors": event[7],

            "coincidence": int(event[8].strip("[]"))
        }

    # ---------------------------------------------------------
    # EVENT WINDOW
    # ---------------------------------------------------------

    def get_window(self, event):

        t0 = event["time"]

        dt = event["tbin"]

        return (
            t0 - dt / 2,
            t0 + dt / 2
        )

    # ---------------------------------------------------------
    # OVERLAP CHECK
    # ---------------------------------------------------------

    def overlaps(self, ev1, ev2):

        s1, e1 = self.get_window(ev1)

        s2, e2 = self.get_window(ev2)

        return not (e1 < s2 or e2 < s1)

    # ---------------------------------------------------------
    # BUILD SUPEREVENTS
    # ---------------------------------------------------------

    def cluster(self):

        parsed = [
            self.parse_event(e)
            for e in self.events
        ]

        # sort by trigger time
        parsed = sorted(parsed, key=lambda x: x["time"])

        used = np.zeros(len(parsed), dtype=bool)

        superevents = []

        for i, ev in enumerate(parsed):

            if used[i]:
                continue

            cluster = [ev]

            used[i] = True

            changed = True

            # -------------------------------------------------
            # ITERATIVE OVERLAP MERGING
            # -------------------------------------------------

            while changed:

                changed = False

                for j, other in enumerate(parsed):

                    if used[j]:
                        continue

                    # overlap with ANY member
                    if any(
                        self.overlaps(member, other)
                        for member in cluster
                    ):

                        cluster.append(other)

                        used[j] = True

                        changed = True

            # -------------------------------------------------
            # REPRESENTATIVE EVENT
            # -------------------------------------------------

            peak = max(
                cluster,
                key=lambda x: x["sigma"]
            )

            # -------------------------------------------------
            # COMBINED METADATA
            # -------------------------------------------------

            start = min(
                self.get_window(c)[0]
                for c in cluster
            )

            stop = max(
                self.get_window(c)[1]
                for c in cluster
            )

            timescales = sorted(
                list(set(c["tbin"] for c in cluster))
            )

            detectors = sorted(
                list(set(
                    "".join(
                        c["detectors"]
                        .replace("[", "")
                        .replace("]", "")
                    )
                    for c in cluster
                ))
            )

            superevent = {

                "peak_time": peak["time"],

                "peak_sigma": peak["sigma"],

                "start": start,

                "stop": stop,

                "duration": stop - start,

                "timescales": timescales,

                "detectors": detectors,

                "ntriggers": len(cluster),

                "events": cluster
            }

            superevents.append(superevent)

        self.superevents = superevents

        return superevents