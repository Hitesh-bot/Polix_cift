#!/usr/bin/env python2.7


import subprocess as subp

# import os,glob
import argparse

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Sets up virtual environment to run bkgclean"
    )
    parser.add_argument(
        "--nature", type=str, help="Nature of the transient, FRB/GRB/GW"
    )
    parser.add_argument(
        "--code_dir",
        help="Full path to the code directory of fluxlimits codes",
        type=str,
        default="/home/czti/CZTI-fast-transients/fluxlimit_codes/",
    )
    args = parser.parse_args()

    # activate_this = "/home/czti/vnv/bin/activate_this.py"
    # execfile(activate_this, dict(__file__=activate_this))
    # exec(compile(open(activate_this, "rb").read(), activate_this, 'exec'), dict(__file__=activate_this))
    code_dir = args.code_dir
    if args.nature == "FRB":
        subp.call(
            f"python {code_dir}/run_bkgclean.py --timespan 20.0 -b 0.01 -b 0.1 -b 1.0 --code_dir {code_dir}",
            shell=True,
        )

    else:
        subp.call(
            f"python {code_dir}/run_bkgclean.py --timespan 100.0 -b 0.1 -b 1.0 -b 10.0 --code_dir {code_dir}",
            shell=True,
        )
