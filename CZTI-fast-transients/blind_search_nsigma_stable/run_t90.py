import numpy as np
import os
import argparse
import glob
#<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#test command to run mannually
# python run_t90.py timestamp tbin pre post --dir data_directory --filename_string orbit_nmber
# 
# example command:
# python run_t90.py 439525000.0 1.024 50 50 
# --dir /mnt/nas3_czti/czti_data/local_level2/20231205_A13_077T01_9000005984_level2/czti/orbit/44279 
# --filename_string 44279


#<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
parser = argparse.ArgumentParser()
# parser.add_argument("infile", help="File with windows", type=str)
parser.add_argument("triggertime", help="Triggertime, name etc", type=str)
parser.add_argument("tbin", help="Binning to use", type=float)
parser.add_argument("pre", help="Interval around triggertime to choose.", type=float)
parser.add_argument("post", help="Interval around triggertime to choose.", type=float)
parser.add_argument("-q", help="Use only this quad", default=None, type=int)
parser.add_argument("-exclude", help="Exclude this quad", action='append', type=int)
parser.add_argument('-v','--veto',action='store_true',help="Specify this argument to use VETO lc")
parser.add_argument('--gstart',help="Specify the GRB window start time in AstroSat time", default=None, type=float)
parser.add_argument('--gstop',help="Specify the GRB window STOP time in AstroSat time", default=None, type=float)
parser.add_argument('--runs',help="Specify the number of runs, default = 5000", default=5000, type=float)
parser.add_argument('--dir',help="data directory", type=str)
parser.add_argument('--filename_string',help="filename string at the start", type=str)

# parser.add_argument("nruns", help="Number of runs", type=int)
args = parser.parse_args()


# times, tstarts, tstops = np.genfromtxt(args.infile, delimiter=',', unpack=True, skip_header=1)
# tbin = float(args.tbin)
time = args.triggertime
tbin = float(args.tbin)

quad_sel = ''
if args.q is not None:
    quads_to_not_use = [0,1,2,3]
    quads_to_not_use.remove(args.q)
    
    for i in quads_to_not_use:
        quad_sel += f' --exclude_quads {i}'

if args.exclude is not None:
    quad_sel = ''
    for i in args.exclude:
        quad_sel += f' --exclude_quads {i}'


def lc(tbin, args):
    if args.veto:
        #44279_veto_4.0_0_Q2.fits
        return f'{args.dir}/lcs/{args.filename_string}_veto_{tbin}'
        
    else:
        # 44279_16.384_3_Q1.lc
        return f'{args.dir}/lcs/{args.filename_string}_{tbin}'
    

def outfile(tbin, args):
    # Ensure the output directory exists
    os.makedirs(f'{args.dir}/t90results/{args.triggertime}', exist_ok=True)
    
    if args.veto:
        return f'{args.dir}/t90results/{args.triggertime}/t90_{args.filename_string}_{tbin}_veto'
    else:
        return f'{args.dir}/t90results/{args.triggertime}/t90_{args.filename_string}_{tbin}_czt'


def command_run_t90_auto(time, tbin, tstart, tstop, nruns=5000):
    return f"python3 {os.path.dirname(__file__)}/t90_sampling.py {lc(tbin, args)} {args.pre} {args.post} --outfile {outfile(tbin, args)} --triggertime {time} --tstart {tstart} --tstop {tstop} --n_runs {nruns}  {quad_sel} --no_recenter 2>/dev/null"

def command_run_t90(time, tbin):
    print(f"Running t90 without buffer: time={time}, tbin={tbin}")
    return f"python3 {os.path.dirname(__file__)}/t90_sampling.py {lc(tbin, args)} {args.pre} {args.post} --outfile {outfile(tbin, args)} --triggertime {time} {quad_sel} 2>/dev/null"


def run_t90_with_buffer(time, tbin, gstart, gstop, max_attempts=3):
    attempt = 0
    t05 = 0
    t95 = 0
    while attempt < max_attempts:
        command = command_run_t90_auto(time, tbin, gstart, gstop)
        os.system(command)
        
        # Read output file to check t05 and t95
        result_file = glob.glob(f"{outfile(tbin,args)}_*.txt")
        if len(result_file) > 0:
            with open(result_file[0], 'r') as f:
                lines = f.readlines()
                for line in lines:
                    if "t05" in line:
                        t05 = float(line.split()[-1])
                    if "t95" in line:
                        t95 = float(line.split()[-1])
        else:
            print("Warning: Result file not found. Skipping buffer increase.")
            break
        
        if t05 - gstart < args.tbin or gstop - t95 < args.tbin:
            gstart += args.tbin
            gstop += args.tbin
            attempt += 1
            print(f"Increasing buffer: Attempt {attempt}, New gstart={gstart}, New gstop={gstop}")
        else:
            break
    
if args.gstart is not None and args.gstop is not None:
    run_t90_with_buffer(time, tbin, args.gstart, args.gstop)
else:
    print('No tstop tstart')
    os.system(command_run_t90(time, tbin))

