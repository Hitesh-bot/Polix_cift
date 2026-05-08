import numpy as np
import pandas as pd
from astropy.time import Time
import os
import fnmatch
import subprocess as subp
import argparse
import pexpect

parser = argparse.ArgumentParser()
parser.add_argument("-nrows", help="Number of orbits to check (default= 100)",default= 100, type= int)
parser.add_argument("-process", help="Process unprocessed orbits (default= False)",default= False, type=bool)
args = parser.parse_args()

def isot_to_astrosat(time):
    time0 = '2010-01-01T00:00:00'
    t0 = Time(time0,format='isot',scale='utc')
    t = Time(time,format='isot',scale='utc')
    dt = t - t0
    return dt.sec

def mkf(obsid, orbit):
    return(f'''rsync -vzrutP -e 'ssh -o "ProxyCommand ssh -A czti@10.112.5.88 -W %h:%p"' 
    'cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/*.mkf' 
    data/level2/{obsid}/czti/orbit/{orbit}_V1.0''')

def m0(obsid, orbit):
    return(f'''rsync -vzrutP -e 'ssh -o "ProxyCommand ssh -A czti@10.112.5.88 -W %h:%p"' 
    'cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*_bc.evt /data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*livetime.fits' 
    data/level2/{obsid}/czti/orbit/{orbit}_V1.0/modeM0''')
    

def sync(command):
    czti_token = os.environ['czti_vb_token']
    arun_token = os.environ['arun_token']
    child = pexpect.spawn(command)
    # child.expect("czti@10.112.5.88's password:")
    # child.sendline(czti_token)
    child.expect("cztipoc@192.168.11.37's password:")
    child.sendline(arun_token)
    child.interact()

n_rows = args.nrows
## Check if NAS is connected
if os.path.exists('/mnt/nas2_czti/czti/'):
    url = 'http://www.iucaa.in/~astrosat/czti_dqr/orbitinfo.csv'
    df = pd.read_csv(url, nrows = n_rows)

    df = df.drop(['observer', 'obj'], axis = 1)
    df['tstart'] = df['tstart'].apply(isot_to_astrosat)
    df['tend'] = df['tend'].apply(isot_to_astrosat)
    df = df[df['obsname'].str.split(pat = '_', expand = True)[5].notnull()]
    split = df['obsname'].str.split(pat = '_', expand = True)
    df['obsid'] = split[0]+'_'+split[1]+'_'+split[2]+'_'+split[3]+'_'+split[4]
    df['orbit'] = split[5]
    grp = df.groupby('obsid')
    obsids = list(grp.groups)

    with open('proc_obsids_new.txt', 'r') as file:
        file.seek(0)
        data = file.readlines()
        data = list(set(data))
        data.sort()
        lines= []
        for line in data:
            lines.append(line)
        file.close()
        
    with open('scan_list.txt', 'w') as file:
        file.seek(0)
        file.writelines(lines)
        file.close()

    with open('scan_list.txt', 'r') as file:
                file.seek(0)
                data = file.readlines()
                processed = []
                for line in (data):
                    processed.append(line.strip())

    not_processed_obs = []
    not_present =[]
    not_proc = open("Not_processed", 'w')
    for obs in obsids:
        diff = df[df['obsid'] == obs]
        grp_orb = diff.groupby('orbit')
        orbits = list(grp_orb.groups)
        for orb in orbits:
            obs_proc = f"{obs}_{orb}"
            path = f"/mnt/nas2_czti/czti/level2/{obs}/czti/orbit"
            path_local = f"/mnt/nas2_czti/czti/local_level2/{obs}/czti/orbit"
            orb_path = os.path.join(path, f"{orb}_V1.0")
            orb_path_local = os.path.join(path_local, f"{orb}_V1.0")
            ## Case1: Obsid has not been processed i.e. not in proc_obsids_new
            if obs_proc not in processed:
                not_processed_obs.append(obs_proc)  
                not_proc.write(f"Obsid with orbit: {obs_proc} not processed"+'\n')
                # print(f"Obsid with orbit: {obs_proc} not processed")

            ## Case: Obsid has not been processed properly
            else:
                if os.path.exists(orb_path):
                    files = os.listdir(orb_path)
                    mkf_count = len(fnmatch.filter(files, '*.mkf'))
                    path_new = os.path.join(orb_path, "modeM0")
                    filess = os.listdir(path_new)
                    bc_count = len(fnmatch.filter(filess, '*_bc.evt'))
                    bc_lt_count = len(fnmatch.filter(filess, '*_bc_livetime.fits'))
                    if mkf_count == 1 and bc_count == 1 and bc_lt_count == 1:
                        level = True
                    else:
                        level = False
                        not_processed_obs.append(f"{obs}_{orb}")
                        not_proc.write(f"Obsid: {obs_proc} files missing / empty in level2"+'\n')
                        # print(f"Obsid: {obs_proc} files missing / empty")
                else:
                    ## Case3: Obsid has been processed but not present in NAS
                    level = False
                    # not_processed_obs.append(obs_proc)
                    not_proc.write(f"Obsid: {obs_proc} not in NAS level_2"+'\n')
                    # print(f"Obsid: {obs_proc} not in NAS")  
                if level==True:
                    if os.path.exists(orb_path_local):
                        files = os.listdir(orb_path_local)
                        count = len(fnmatch.filter(files, f'{orb}_*.lc'))
                        if count != 36:
                            # not_processed_obs.append(f"{obs}_{orb}")
                            not_present.append(f"{obs}_{orb}")
                            not_proc.write(f"Obsid: {obs_proc} files missing / empty in local_level2"+'\n')
                            # print(f"Obsid: {obs_proc} files missing / empty")
                        else:
                            continue
                    else:
                        ## Case3: Obsid has been processed but not present in NAS
                        not_present.append(obs_proc)
                        not_proc.write(f"Obsid: {obs_proc} not in NAS local_level2"+'\n')
                        # print(f"Obsid: {obs_proc} not in NAS")
                else:
                    continue

    not_proc.close()
    not_processed_obs = [*set(not_processed_obs)]
    if len(not_processed_obs)==0:
        print("All files have been processed :)")
    else:
        print('Number of Orbits not processed: ',len(not_processed_obs))
        pass

    if args.process: 
        diff = df.loc[df['obsname'].isin(not_processed_obs)]
        split = diff['obsname'].str.split(pat = '_', expand = True)
        diff['obsid'] = split[0]+'_'+split[1]+'_'+split[2]+'_'+split[3]+'_'+split[4]
        diff['orbit'] = split[5]
        grp = diff.groupby('obsid')
        obsidz = list(grp.groups)
        print('Obsids: ', obsidz, len(obsidz))
        for i in range(len(obsidz)):
            print(f"Processing - {obsidz[i]}")
            subp.call(f'mkdir -p /home/czti/grb_search/data/level2/{obsidz[i]}/czti/orbit', shell=True)
            print('Made folder for OBSID')
            orbitz = grp.get_group(obsidz[i])['orbit'].to_numpy()
            print('Orbits to be processed -', len(orbitz))
            for j in range(len(orbitz)):
                try:
                    print(orbitz[j])
                    subp.call(f'mkdir -p /home/czti/grb_search/data/level2/{obsidz[i]}/czti/orbit/{orbitz[j]}_V1.0/modeM0', shell=True)
                except:
                    print("Folder exists, check if already processed.")
                # try:
                    # sync(mkf(obsidz[i], str(orbitz[j]+ '_V1.0')))
                    # sync(m0(obsidz[i], str(orbitz[j]+ '_V1.0')))
                    # print(b)
                # except:
                # print('Folder Structure Wrong in arun')
                try:
                    sync(mkf(obsidz[i], orbitz[j]))
                    sync(m0(obsidz[i], orbitz[j]))
                    print("Files Downloaded")
                except:
                    print("Files Not Downloaded Properly")
               
                try:
                    print('python new_scripts/run_them_all.py')
                    subp.call('python new_scripts/run_them_all.py', shell = True)
                    print(obsidz[i]+'_'+orbitz[j])
                    proc = open('proc_scan_new.txt','a')
                    proc.write(obsidz[i]+'_'+orbitz[j]+'\n')
                    proc.close()
                except:
                    print("Processing issue")
        
        print('All orbits available processed -',diff['obsname'])

    # else:
    #     print(f"Reprocess Obsids: {not_processed_obs}")
else:
    print("Can't check- NAS not connected")
