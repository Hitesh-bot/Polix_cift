import subprocess, glob, os, sys
from astropy.io import fits

def check_and_add_header(directory):
	all_bclivetime = sorted(glob.glob(directory+'/czti/orbit/*/modeM0/*bc_livetime.fits'))
	for ltfile in all_bclivetime:
		hdul = fits.open(ltfile)
		hdr = hdul[0].header
		if('LV_BINSIZE' not in hdr):
			print("Header Keyword Missing")
			hdr['LV_BINSIZE'] = 1.0
			hdul.writeto(ltfile,overwrite=True)
			print("Missing Header Keyword Added")
		else:
			hdul.close()
			continue

# processed = open('/home/czti/grb_search/proc_obsids_new.txt','r').readlines()
dir_queue = sorted(glob.glob('/home/czti/grb_search/data/level2/*'))

print(dir_queue)

flag_proc = False
flag_plot = False

if(dir_queue != []):
	for directory in dir_queue:
		orbit_queue = sorted(glob.glob(f'{directory}/czti/orbit/*'))
		dirname = os.path.basename(directory)
		print(dirname, orbit_queue)
		check_and_add_header(directory)
		# if(dirname+'\n' in processed):
		# 	print("Obs-ID already processed once, moving on...Sike you thought")
		# 	#continue
		
		try:
			return_val = subprocess.call('python /home/czti/CZTI-fast-transients/grb_search/find_grbs.py '+dirname,shell=True)
			print("Processing done, check if successful")
			if return_val == 0: flag_proc = True
		except:
			print("Error in find_grbs.py processing")
		try:
			return_val = subprocess.call('python /home/czti/CZTI-fast-transients/grb_search/all_plot.py '+dirname,shell=True)
			print("Plotting done, check if successful")
			if return_val == 0: flag_plot = True
		except:
			print("Error in all_plot.py plotting")

		if(flag_proc and flag_plot):
			print("Moving files")

			if os.path.exists('/mnt/nas2_czti/czti/'):
				subprocess.call(f'rsync --remove-source-files -vzrutP /home/czti/grb_search/data/local_level2/{dirname} /mnt/nas2_czti/czti/local_level2', shell=True)
				subprocess.call(f'rm -r /home/czti/grb_search/data/local_level2/{dirname}', shell = True)
				subprocess.call(f'rsync --remove-source-files -vzrutP /home/czti/grb_search/data/level2/{dirname} /mnt/nas2_czti/czti/level2', shell=True)
				subprocess.call(f'rm -r /home/czti/grb_search/data/level2/{dirname}', shell = True)
				print('Transferred to NAS')
			else:
				print('NAS-2 not connected')
				try:
					cmd = f"rsync -vzrutP -e ssh /home/czti/grb_search/data/local_level2/{dirname} czti@10.112.5.88:/mnt/data2/czti/data/local_level2/."
					p = subprocess.Popen(cmd, shell = True)
					p.wait()
					subprocess.call(f'rm -r /home/czti/grb_search/data/local_level2/{dirname}', shell = True)

					comd = f"rsync -vzrutP -e ssh /home/czti/grb_search/data/level2/{dirname} czti@10.112.5.88:/mnt/data2/czti/data/level2/."
					q = subprocess.Popen(comd, shell = True)
					q.wait()
					subprocess.call(f'rm -r /home/czti/grb_search/data/level2/{dirname}', shell = True)
					print('Sent to Data2 on Varun PC')

				except:
					print('Varun PC not found, Cannot move the files')

			for orbit in orbit_queue:
				orbname = os.path.basename(orbit)
				toproc = open('/home/czti/grb_search/proc_obsids_new.txt','a')
				toproc.write(dirname+'_'+orbname[:-5]+'\n')
				toproc.close()
			print('Last Proc File updated\n')
		else:
			print(f"Obsid - {directory}\nProcessing NOT completed, Files NOT Transferred and Last Proc File NOT Updated.")
			sys.exit(1)
