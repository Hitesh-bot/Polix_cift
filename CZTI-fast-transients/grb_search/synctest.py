import os, pexpect

def sync(obsid, orbit):
    mkf = '''rsync --dry-run -vzrutP -e 'ssh -o "ProxyCommand ssh -A czti@10.112.5.88 -W %h:%p"' 
        'cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/*.mkf' 
        data/level2/{obsid}/czti/orbit/{orbit}'''.format(obsid = obsid, orbit = orbit)

    m0 = '''rsync --dry-run -vzrutP -e 'ssh -o "ProxyCommand ssh -A czti@10.112.5.88 -W %h:%p"' 
        'cztipoc@192.168.11.37:/data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*livetime.fits /data2/czti/level2/{obsid}/czti/orbit/{orbit}/modeM0/*bc.evt' 
        data/level2/{obsid}/czti/orbit/{orbit}/modeM0'''.format(obsid = obsid, orbit = orbit) 

    czti_token = os.environ['czti_vb_token']
    arun_token = os.environ['arun_token']
    child = pexpect.spawn(mkf)
    child.expect("czti@10.112.5.88's password:")
    child.sendline(czti_token)
    child.expect("cztipoc@192.168.11.37's password:")
    child.sendline(arun_token)
    child = pexpect.spawn(m0)
    child.expect("czti@10.112.5.88's password:")
    child.sendline(czti_token)
    child.expect("cztipoc@192.168.11.37's password:")
    child.sendline(arun_token)
    child.interact()

sync('20220619_A11_097T24_9000005196_level2', '36370_V1.0')