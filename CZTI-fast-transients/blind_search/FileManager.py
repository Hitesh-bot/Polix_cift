import os
import glob
import subprocess as subp
from typing import TYPE_CHECKING
from slack_bot import cift_message
import shutil
import pandas as pd
from filelock import FileLock

if TYPE_CHECKING:
    from logging import Logger

class FileManager:

    def __init__(self, obsid: str, orbit: str, config: dict, logger: "Logger") -> None:
        
        self.obsid = obsid
        self.orbit = orbit

        self.is_on_local = config["is_on_local"]
        self.move_to_local = config["move_to_local"]

        if self.is_on_local: self.data_dir: str = config["local_dir_format"].format(self.obsid, self.orbit)
        else: self.data_dir: str = config["remote_dir_format"].format(self.obsid, self.orbit)

        self.test_dir: str = config["data_dir_format"].format(self.obsid, self.orbit)
        
        self.logger = logger

        self.mkf_threshold_file = config["mkf_threshold_file"]
        self.lt_time_bin = config["czt_lt_tbin"]
        self.rm_intermediate = config["rm_intermediate_files"]
        self.event_files_present = False

    
    def download(self) -> bool:
        
        level2_datafolder = self.data_dir.replace('level1', 'level2')
        level1_datafolder = level2_datafolder.replace('level2', 'level1')
        self.logger.info(f"Level2 data folder : {level2_datafolder} and level1 data folder: {level1_datafolder}")
        
        level2_testfolder = self.test_dir.replace('level1', 'level2')
        level1_testfolder = level2_testfolder.replace('level2', 'level1')
        self.logger.info(f"Level2 test folder: {level2_testfolder} and Level1 test folder : {level1_testfolder}")
        
        qc = glob.glob(f"{level2_testfolder}/modeM0/*_quad_clean.evt")
        lt = glob.glob(f"{level2_testfolder}/modeM0/*_quad_livetime.fits")
        bp = glob.glob(f"{level2_testfolder}/modeM0/*_quad_badpix.fits")
        mkf = glob.glob(f"{level2_testfolder}/*mkf")

        if len(qc) != 0 and len(bp) != 0 and len(lt) != 0 and len(mkf) != 0:
            self.logger.info(f"L2 data already present for orbit {self.orbit}")
            self.event_files_present = True
            return True
        
        l1 = glob.glob(f"{level1_testfolder}/modeM0/*{self.orbit}*_level1.fits")
        ssl1 = glob.glob(f"{level1_testfolder}/modeSS/*{self.orbit}*_level1.fits")
        tct = glob.glob(f"{level1_testfolder}/aux/*{self.orbit}*_level1.tct")

        if len(l1) > 0 and len(ssl1) > 0 and len(tct) > 0 and len(mkf) > 0:
            self.logger.info(f"L1 data already present for orbit {self.orbit}")

            self.l1_file   = l1[0]
            self.ssl1_file = ssl1[0]
            self.tct_file  = tct[0]
            self.mkf_file  = mkf[0]

            return True
        
        l1_file   = f"{level1_datafolder}/modeM0/*_level1.fits"
        ssl1_file = f"{level1_datafolder}/modeSS/*_level1.fits"
        tct_file  = f"{level1_datafolder}/aux/*_level1.tct"
        mkf_file  = f"{level2_datafolder}/*_level2.mkf"
        
        subp.call(f"mkdir -p {level1_testfolder}", shell=True)
        subp.call(f"mkdir -p {level2_testfolder}", shell=True)
        subp.call(f"mkdir -p {level2_testfolder}/modeM0", shell=True)
        
        l1 = glob.glob(f"{level1_testfolder}/modeM0/*level1.fits")
        ssl1 = glob.glob(f"{level1_testfolder}/modeSS/*level1.fits")
        tct = glob.glob(f"{level1_testfolder}/aux/*.tct")

        if len(l1) != 0 and len(ssl1) != 0 and len(tct) != 0 and len(mkf) != 0:
            self.logger.info("L1 data present in different naming convention")

        elif self.is_on_local:

            # self.logger.info("Copying L1 data locally")
            # subp.call(f"rsync -vzrutP {l1_file} {level1_testfolder}/modeM0/", shell=True)
            # subp.call(f"rsync -vzrutP {ssl1_file} {level1_testfolder}/modeSS/", shell=True)
            # subp.call(f"rsync -vzrutP {tct_file} {level1_testfolder}/aux/", shell=True)
            # subp.call(f"rsync -vzrutP {mkf_file} {level2_testfolder}/", shell=True)
                 
            pass

        else:

            self.logger.info(f"Downloading \t{self.obsid}_{self.orbit}")
            cift_message(f"Downloading \t{self.obsid}_{self.orbit}")
            subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{l1_file} {level1_testfolder}/modeM0/", shell=True)
            subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{ssl1_file} {level1_testfolder}/modeSS/", shell=True)
            subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{tct_file} {level1_testfolder}/aux/", shell=True)
            subp.call(f"rsync -vzrutP cztipoc@192.168.11.37:{mkf_file} {level2_testfolder}/", shell=True)
            
            
        if len(glob.glob(f"{level1_testfolder}/*/*")) + len(glob.glob(f"{level2_testfolder}/*.mkf")) < 4:
            self.logger.error(f"Data missing \t{self.obsid}_{self.orbit}")
            cift_message(f"Data missing \t{self.obsid}_{self.orbit}")
            missing_data_file = "/home/czti/user_area/abhinav/Missing_Orbits.csv"
            data = pd.DataFrame({'Missing Orbits':[f"{self.obsid}_{self.orbit}"]})
            if os.path.exists(missing_data_file):
                df = pd.read_csv(missing_data_file)
                combined_df = pd.concat([df, data]).drop_duplicates(subset=['Missing Orbits'], keep='first')
                combined_df.to_csv(missing_data_file, index=False)
            else:
                data.to_csv(missing_data_file, index=False)
            cift_message(f"Logged missing data for orbit {self.obsid}_{self.orbit} in Missing_Orbits.csv")
            return False
        
        l1_file   = glob.glob(f"{level1_testfolder}/modeM0/*_level1.fits")[0]
        ssl1_file = glob.glob(f"{level1_testfolder}/modeSS/*_level1.fits")[0]
        tct_file  = glob.glob(f"{level1_testfolder}/aux/*_level1.tct")[0]
        mkf_file  = glob.glob(f"{level2_testfolder}/*_level2.mkf")[0]
        
        self.logger.info(f"Copying l1 files to standard naming convention")
        subp.call(f"mv -f {l1_file} {l1_file.replace('cztM0', '_{}cztM0'.format(self.orbit))}", shell=True)
        subp.call(f"mv -f {ssl1_file} {ssl1_file.replace('cztSS', '_{}cztSS'.format(self.orbit))}", shell=True)
        subp.call(f"mv -f {tct_file} {tct_file.replace('czt_', '_{}czt_'.format(self.orbit))}", shell=True)

        self.l1_file   = glob.glob(f"{level1_testfolder}/modeM0/*_level1.fits")[0]
        self.ssl1_file = glob.glob(f"{level1_testfolder}/modeSS/*_level1.fits")[0]
        self.tct_file  = glob.glob(f"{level1_testfolder}/aux/*_level1.tct")[0]
        self.mkf_file  = mkf_file

        return True
    
    def run_pipeline(self) -> bool:
        if self.event_files_present: 
            self.logger.info(f"Data already processed for orbit {self.orbit}")
            cift_message(f"Data already processed for orbit {self.orbit}")
            return True

        # self.ensure_files_exist()

        self.l2_fits            = self.l1_file.replace("level1", "level2")
        self.hdr_file           = self.l1_file.replace(".fits", ".hdr")
        self.bunch_file         = self.l1_file.replace(".fits", "_bunch.fits")
        self.l2_evt             = self.l2_fits.replace(".fits", ".evt")
        self.ssl2_fits          = self.l2_evt.replace(".evt", "_ssl2.fits")
        self.sshdr_file         = self.ssl1_file.replace(".fits", ".hdr")
        self.ssbunch_file       = self.ssl1_file.replace(".fits", "_bunch.fits")
        self.bc_evt_file        = self.l2_evt.replace(".evt", "_bc.evt")
        self.bc_livetime        = self.l2_evt.replace(".evt", "_bc_livetime.fits")
        self.bc_bunch_file      = self.l2_evt.replace(".evt", "_bc_bunch.fits")
        self.gti_file           = self.mkf_file.replace(".mkf", ".gti")
        self.nc_file            = self.bc_evt_file.replace("bc", "bc_nc")
        self.nc_badpix_file     = self.bc_evt_file.replace("bc.evt", "bc_nc_badpix.fits")
        self.datasel_file       = self.bc_evt_file.replace("bc", "bc_ds")
        self.sbc_livetime_file  = self.bc_evt_file.replace("bc.evt", "quad_livetime.fits")
        self.sbc_file           = self.nc_file.replace(".evt", "_sbc.evt")
        self.hbc_file           = self.sbc_file.replace(".evt", "_hbc.evt")
        self.fc_file            = self.hbc_file.replace(".evt", "_fc.evt")
        self.fc_badpix_file     = self.nc_badpix_file.replace(".fits", "_fc.fits")
        self.evtsing_file       = self.hbc_file.replace(".evt", "_single.evt")
        self.evtdoub_file       = self.hbc_file.replace(".evt", "_double.evt")
        self.quad_cleanevt      = self.bc_evt_file.replace("bc", "quad_clean")
        self.flag_badpix        = self.l2_fits.replace(".fits", "_quad_badpix.fits")
        s2e_command = (f"cztscience2event infile={self.l1_file} TCTfile={self.tct_file} "
        + f"outfile={self.l2_fits} hdrInfoFile={self.hdr_file} bunchfile={self.bunch_file} "
        + f"nPackets=100000 clobber=y history=y debug=y > /dev/null 2>&1")
        self.logger.debug(s2e_command)
        code = subp.call(s2e_command, shell=True)

        if code != 0:
            self.logger.error(f"cztscience2event failed")
            cift_message(f"Orbit {self.orbit}: cztscience2event failed")
            return False
        self.logger.info(f"cztscience2event done")
        cift_message(f"Orbit {self.orbit}: cztscience2event done")

        s2e_ss_command = (f"cztscience2event infile={self.ssl1_file} TCTfile={self.tct_file} "
        + f"outfile={self.ssl2_fits} hdrInfoFile={self.sshdr_file} bunchfile={self.ssbunch_file} "
        + f"nPackets=100000 clobber=y history=y debug=y > /dev/null 2>&1")
        self.logger.debug(s2e_ss_command)
        code = subp.call(s2e_ss_command, shell=True)

        if code != 0:
            self.logger.error(f"cztscience2event failed")
            cift_message(f"Orbit {self.orbit}: cztscience2event failed")
            return False
        self.logger.info(f"cztscience2event done")
        cift_message(f"Orbit {self.orbit}: cztscience2event done")

        pha2e_command = (f"cztpha2energy infile={self.l2_fits} outfile={self.l2_evt} "
        + f"tempextfile={self.ssl2_fits} clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(pha2e_command)
        code = subp.call(pha2e_command, shell=True)

        if code != 0:
            self.logger.error(f"cztpha2energy failed")
            cift_message(f"Orbit {self.orbit}: cztpha2energy failed")
            return False
        self.logger.info(f"cztpha2energy done")
        cift_message(f"Orbit {self.orbit}: cztpha2energy done")

        bc_command = (f"cztbunchclean infile={self.l2_evt}  bunchfile={self.bunch_file} "
        + f"outfile={self.bc_evt_file} livetimefile={self.bc_livetime} outbunchfile={self.bc_bunch_file} "
        + f"bunchdeftime=30 bunch_length_thresh=20 livetime_binsize=0.064 "
        + f"skipT1=0 skipT2=0 skipT3=0 clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(bc_command)
        code = subp.call(bc_command, shell=True)

        if code != 0:
            self.logger.error(f"cztbunchclean failed")
            cift_message(f"Orbit {self.orbit}: cztbunchclean failed")
            return False
        self.logger.info(f"cztbunchclean done")
        cift_message(f"Orbit {self.orbit}: cztbunchclean done")

        gti_command = (f"cztgtigen  eventfile={self.bc_evt_file} mkffile={self.mkf_file} "
        + f"thresholdfile={self.mkf_threshold_file} outfile={self.gti_file} "
        + f"usergtifile=\"-\" minexposure=1.05 history=y clobber=y > /dev/null 2>&1")
        self.logger.debug(gti_command)
        code = subp.call(gti_command, shell=True)

        if code != 0:
            self.logger.error(f"cztgtigen failed")
            cift_message(f"Orbit {self.orbit}: cztgtigen failed")
            return False
        self.logger.info(f"cztgtigen done")
        cift_message(f"Orbit {self.orbit}: cztgtigen done")

        nc_command = (f"cztnoisypixclean infile={self.bc_evt_file} outfile={self.nc_file} "
            + f"outbadpixfile={self.nc_badpix_file} clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(nc_command)
        code = subp.call(nc_command, shell=True)

        if code != 0:
            self.logger.error(f"cztnoisypixclean failed")
            cift_message(f"Orbit {self.orbit}: cztnoisypixclean failed")
            return False
        self.logger.info(f"cztnoisypixclean done")
        cift_message(f"Orbit {self.orbit}: cztnoisypixclean done")

        ds_command = (f"cztdatasel infile={self.nc_file} gtifile={self.gti_file} "
            + f"gtitype='QUAD' outfile={self.datasel_file} clobber=\'y\' history=\'n\' > /dev/null 2>&1")
        self.logger.debug(ds_command)
        code = subp.call(ds_command, shell=True)

        if code != 0:
            self.logger.error(f"cztdatasel failed")
            cift_message(f"Orbit {self.orbit}: cztdatasel failed")
            return False
        self.logger.info(f"cztdatasel done")
        cift_message(f"Orbit {self.orbit}: cztdatasel done")

        sbc_command = (f"cztsuperbunchclean infile={self.datasel_file} inbunchfile={self.bc_bunch_file} "
        + f"inlivetimefile={self.bc_livetime} outlivetimefile={self.sbc_livetime_file} outfile={self.sbc_file} "
        + f"clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(sbc_command)
        code = subp.call(sbc_command, shell=True)

        if code != 0:
            self.logger.error(f"cztsuperbunchclean failed")
            cift_message(f"Orbit {self.orbit}: cztsuperbunchclean failed")
            return False
        self.logger.info(f"cztsuperbunchclean done")
        cift_message(f"Orbit {self.orbit}: cztsuperbunchclean done")

        hbc_command = (f"cztheavybunchclean infile={self.sbc_file} inbunchfile={self.bc_bunch_file} "
            + f"outfile={self.hbc_file} clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(hbc_command)
        code = subp.call(hbc_command, shell=True)

        if code != 0:
            self.logger.error(f"cztheavybunchclean failed")
            cift_message(f"Orbit {self.orbit}: cztheavybunchclean failed")
            return False
        self.logger.info(f"cztheavybunchclean done")
        cift_message(f"Orbit {self.orbit}: cztheavybunchclean done")

        fc_command = (f"cztflickpixclean infile={self.hbc_file} inbadpixfile={self.nc_badpix_file} "
            + f"outfile={self.fc_file} outbadpixfile={self.fc_badpix_file} clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(fc_command)
        code = subp.call(fc_command, shell=True)

        if code != 0:
            self.logger.error(f"cztflickpixclean failed")
            cift_message(f"Orbit {self.orbit}: cztflickpixclean failed")
            return False
        self.logger.info(f"cztflickpixclean done")
        cift_message(f"Orbit {self.orbit}: cztflickpixclean done")

        evtsep_command = (f"czteventsep infile={self.fc_file} outfile_single={self.evtsing_file} "
            + f"outfile_double={self.evtdoub_file} writedblevt=y clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(evtsep_command)
        code = subp.call(evtsep_command, shell=True)

        if code != 0:
            self.logger.error(f"czteventsep failed")
            cift_message(f"Orbit {self.orbit}: czteventsep failed")
            return False
        self.logger.info(f"czteventsep done")
        cift_message(f"Orbit {self.orbit}: czteventsep done")

        evtcor_command = (f"cztevtencor infile={self.evtsing_file} outfile='-' "
            + f"applylld=y applyuld=y timegcor=y clobber=y history=y > /dev/null 2>&1")
        self.logger.debug(evtcor_command)
        code = subp.call(evtcor_command, shell=True)

        if code != 0:
            self.logger.error(f"cztevtencor failed")
            cift_message(f"Orbit {self.orbit}: cztevtencor failed")
            return False
        self.logger.info(f"cztevtencor done")
        cift_message(f"Orbit {self.orbit}: cztevtencor done")

        evtclean_command = f'cztevtclean infile={self.evtsing_file} outfile={self.quad_cleanevt} \
            alphaval="0" vetorange="0" clobber=y isdoubleEvent=n history=y > /dev/null 2>&1'
        self.logger.debug(evtclean_command)
        code = subp.call(evtclean_command, shell=True)

        if code != 0:
            self.logger.error(f"cztevtclean failed")
            cift_message(f"Orbit {self.orbit}: cztevtclean failed")
            return False
        self.logger.info(f"cztevtclean done")
        cift_message(f"Orbit {self.orbit}: cztevtclean done")

        flbp_command = f"cztflagbadpix nbadpixFiles=1 badpixfile={self.fc_badpix_file} \
            outfile={self.flag_badpix} clobber=y history=y debug=no > /dev/null 2>&1"
        self.logger.debug(flbp_command)
        code = subp.call(flbp_command, shell=True)

        if code != 0:
            self.logger.error(f"cztflagbadpix failed")
            cift_message(f"Orbit {self.orbit}: cztflagbadpix failed")
            return False
        self.logger.info(f"cztflagbadpix done")
        cift_message(f"Orbit {self.orbit}: cztflagbadpix done")

        if self.rm_intermediate:
            subp.call(f"rm -f {self.l2_fits} {self.hdr_file} {self.bunch_file} {self.l2_evt} {self.ssl2_fits} "
                + f"{self.sshdr_file} {self.ssbunch_file} {self.bc_livetime} "
                + f"{self.bc_bunch_file} {self.gti_file} {self.nc_file} {self.nc_badpix_file} "
                + f"{self.datasel_file} {self.sbc_file} "
                + f"{self.hbc_file} {self.fc_file} {self.fc_badpix_file} "
                + f"{self.evtsing_file} {self.evtdoub_file}", shell=True)

        return True

    def save_to_local(self, level2_dir, local_level2_dir) -> None:

        if not self.is_on_local: return

        data_level2_dir = self.data_dir.replace("level1", "level2")
        subp.call(f"mkdir -p {data_level2_dir}", shell=True)
        
        data_local_level2_dir = data_level2_dir.replace("/level2/", "/local_level2/")
        subp.call(f"mkdir -p {data_local_level2_dir}", shell=True)
        
        self.logger.info(f"Copying data from {level2_dir} to {data_level2_dir}")
        subp.call(f"rsync -vzrutP {level2_dir}/* {data_level2_dir}/", shell=True)
        
        self.logger.info(f"Copying data from {local_level2_dir} to {data_local_level2_dir}")
        subp.call(f"rsync -vzrutP {local_level2_dir}/* {data_local_level2_dir}/", shell=True)
        
        if self.move_to_local:
            subp.call(f"rm -rf {level2_dir}", shell=True)
            subp.call(f"rm -rf {local_level2_dir}", shell=True)
