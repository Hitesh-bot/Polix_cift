import logging
logging.basicConfig(level = logging.DEBUG, filename = 'new_scripts/autumn_proc.log', format='%(asctime)s - %(levelname)s - %(message)s',
                     datefmt = '%d-%b-%y %H:%M:%S')
logging.info('Nothing to process :)')
logging.info('Queue \n %(dirname)s \t %(orbname)s',{'dirname':'20220619_A11_097T24_9000005196_level2', 'orbname':'36375'})
logging.error('Download failed for orbit %s', 36767)
logging.error('Orbit %s directory exists, check if already processed', 36767)
logging.error('Download failed for orbit %s', 36767)