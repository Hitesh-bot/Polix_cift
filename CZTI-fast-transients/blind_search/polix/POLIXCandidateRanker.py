# polix/POLIXCandidateRanker.py

import sqlite3
import pandas as pd
import numpy as np


class POLIXCandidateRanker:

    # =================================================
    # INIT
    # =================================================

    def __init__(

        self,

        db="polix.db",

        verbose=True

    ):

        self.db = db

        self.verbose = verbose

        self.conn = None

        self.events = None

        self.superevents = None

        self.final_table = None

    # =================================================
    # CONNECT DATABASE
    # =================================================

    def connect(self):

        self.conn = sqlite3.connect(
            self.db
        )

    # =================================================
    # LOAD TABLES
    # =================================================

    def load_tables(self):

        self.events = pd.read_sql_query(

            "SELECT * FROM polix_events",

            self.conn

        )

        self.superevents = pd.read_sql_query(

            "SELECT * FROM superevents",

            self.conn

        )

    # =================================================
    # GET EVENTS FOR SUPEREVENT
    # =================================================

    def get_member_events(

        self,

        super_eventid

    ):

        query = f"""

        SELECT e.*

        FROM polix_events e

        JOIN event_map m

        ON e.eventid = m.eventid

        WHERE m.super_eventid = '{super_eventid}'

        """

        df = pd.read_sql_query(

            query,

            self.conn

        )

        return df

    # =================================================
    # COMPUTE SCORE
    # =================================================

    def compute_score(

        self,

        event_df,

        superevent_row

    ):

        score = 0

        reasons = []

        # =============================================
        # MAX SNR
        # =============================================

        max_snr = event_df["snr"].max()

        if max_snr >= 7:

            score += 8

            reasons.append("Very high SNR")

        elif max_snr >= 6:

            score += 6

            reasons.append("High SNR")

        elif max_snr >= 5:

            score += 4

            reasons.append("Moderate SNR")

        elif max_snr >= 4:

            score += 2

        else:

            score -= 5

        # =============================================
        # COINCIDENCE
        # =============================================

        try:

            coinc = int(
                superevent_row["coinc"]
            )

        except:

            coinc = 0

        if coinc >= 5:

            score += 6

            reasons.append("All quadrants active")

        elif coinc >= 4:

            score += 4

            reasons.append("Strong coincidence")

        elif coinc >= 3:

            score += 2

        else:

            score -= 2

        # =============================================
        # QUADRANT PARTICIPATION
        # =============================================

        quad_bonus = 0

        all_quads = ""

        for q in event_df["quads"]:

            all_quads += str(q)

        unique_quads = set(all_quads)

        nquads = len(unique_quads)

        if nquads >= 5:

            quad_bonus = 5

            reasons.append("Full detector participation")

        elif nquads >= 4:

            quad_bonus = 3

        elif nquads >= 3:

            quad_bonus = 1

        else:

            quad_bonus = -3

        score += quad_bonus

        # =============================================
        # T90
        # =============================================

        czt_t90 = superevent_row["czt_t90"]

        if pd.notna(czt_t90):

            if czt_t90 > 0:

                score += 5

                reasons.append("Valid T90")

            else:

                score -= 3

        else:

            score -= 5

            reasons.append("No valid T90")

        # =============================================
        # SAA DISTANCE
        # =============================================

        try:

            tsaa = float(
                superevent_row["time_since_saa"]
            )

            if tsaa > 1000:

                score += 2

            elif tsaa < 200:

                score -= 4

                reasons.append("Close to SAA")

        except:

            pass

        return score, reasons, max_snr

    # =================================================
    # CLASSIFY
    # =================================================

    def classify(self, score):

        if score >= 18:

            return "GOLD"

        elif score >= 12:

            return "SILVER"

        elif score >= 6:

            return "BRONZE"

        else:

            return "REJECT"

    # =================================================
    # RANK EVENTS
    # =================================================

    def rank(self):

        rows = []

        for _, se in self.superevents.iterrows():

            sid = se["super_eventid"]

            event_df = self.get_member_events(
                sid
            )

            if len(event_df) == 0:

                continue

            score, reasons, max_snr = (

                self.compute_score(
                    event_df,
                    se
                )

            )

            rank = self.classify(score)

            row = {

                "super_eventid": sid,

                "score": score,

                "rank": rank,

                "max_snr": round(
                    max_snr,
                    2
                ),

                "coincidence": se["coinc"],

                "t90": se["czt_t90"],

                "n_events": len(event_df),

                "reasons": "; ".join(reasons)

            }

            rows.append(row)

        self.final_table = pd.DataFrame(rows)

        self.final_table = (

            self.final_table

            .sort_values(

                by="score",

                ascending=False

            )

            .reset_index(drop=True)

        )

    # =================================================
    # PRINT SUMMARY
    # =================================================

    def summary(self, top_n=20):

        print("\n")

        print("="*70)

        print("POLIX FINAL CANDIDATE RANKING")

        print("="*70)

        print("\n")

        for i, row in (

            self.final_table
            .head(top_n)
            .iterrows()

        ):

            print("-"*70)

            print(

                f"#{i+1} "
                f"{row['super_eventid']}"

            )

            print("-"*70)

            print(
                f"Rank        : {row['rank']}"
            )

            print(
                f"Score       : {row['score']}"
            )

            print(
                f"Max SNR     : {row['max_snr']}"
            )

            print(
                f"Coincidence : {row['coincidence']}"
            )

            print(
                f"T90         : {row['t90']}"
            )

            print(
                f"N Events    : {row['n_events']}"
            )

            print(
                f"Reasons     : {row['reasons']}"
            )

            print()

    # =================================================
    # SAVE CSV
    # =================================================

    def save_csv(

        self,

        outfile="POLIX_ranked_candidates.csv"

    ):

        self.final_table.to_csv(

            outfile,

            index=False

        )

        print(

            f"\nSaved ranked table → {outfile}"

        )

    # =================================================
    # RUN ALL
    # =================================================

    def run(self):

        self.connect()

        self.load_tables()

        self.rank()

        self.summary()

        self.save_csv()


# =====================================================
# MAIN
# =====================================================

if __name__ == "__main__":

    ranker = POLIXCandidateRanker(

        db="polix.db"

    )

    ranker.run()