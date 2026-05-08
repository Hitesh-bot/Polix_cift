"""
Modified from the ASIMOV code written by Soumyadeep Bhattacharjee

Uses approximate methods to get an estimate of whether an object would be visible by sat when we don't have the data yet
"""
from skyfield.api import EarthSatellite, load, wgs84
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
import ligo.skymap.plot
from astropy.constants import R_earth
import pandas as pd
import os
import requests
from pathlib import Path
from astropy.time import Time, TimeDelta
from os.path import exists

base_path = "/home/czti/CZTI-fast-transients/fluxlimit_codes/asimov/"
active_txt =base_path + "active.txt"
default_txt = base_path + "DEFAULT.txt"
astrosat_txt = base_path + "ASTROSAT.txt"
lastQueryTimeFile = base_path + "lastAsimovQueryTime.txt"
dot_png = ".png"





def fsatpos(satellite ,dt ):
    """Get data about the satellite using skyfield

    :param satellite: _description_
    :type satellite: _type_
    :param dt: 
    :type dt: Astropy Time
    :return: Dictionary of position, lat, long, ra, dec, dist
    :rtype: Dictionary
    """
    ts = load.timescale()
    t = ts.utc(dt.ymdhms.year,dt.ymdhms.month,dt.ymdhms.day,dt.ymdhms.hour,dt.ymdhms.minute,dt.ymdhms.second)
    geocentric = satellite.at(t)
    coords = {}
    coords["pos"]=geocentric.position.km
    subpoint = wgs84.subpoint(geocentric)
    coords["lat"]=subpoint.latitude.degrees
    coords["lon"]=subpoint.longitude.degrees
    elev=subpoint.elevation.m
    coords["dist"]=np.sqrt(coords["pos"][0]**2+coords["pos"][1]**2+coords["pos"][2]**2)
    ra,dec,dis=geocentric.radec() 
    coords["ra"]=ra.hours
    coords["dec"]=dec.degrees    
    return coords


def isEO(datetime: Time, ra: float, dec: float, Rxy=R_earth.value/1000, Rz=R_earth.value/1000)->bool:
    """Checks whether a particular source will be earch occulted for ASTROSAT

    :param datetime: Time at which to check
    :type datetime: astropy.time.Time
    :param ra: RA of source
    :type ra: float
    :param dec: dec of source
    :type dec: float
    :return: Whether the source is occulted
    :rtype: boolean
    """
    satellite = updateActive()
    k=Rxy/Rz
    satpos=fsatpos(satellite, datetime)

    grbz=k*np.cos(np.pi/180*(90-dec))
    grbx=np.sin(np.pi/180*(90-dec))*np.cos(np.pi/180*ra)
    grby=np.sin(np.pi/180*(90-dec))*np.sin(np.pi/180*ra)

    satz=satpos["pos"][2]*k
    satx=satpos["pos"][0]
    saty=satpos["pos"][1]
 
    dis=(satx**2+saty**2+satz**2)**0.5
    disgrb=(grbx**2+grby**2+grbz**2)**0.5

    an=np.arccos((satx*grbx+saty*grby+satz*grbz)/(dis*disgrb)) 

    if an<=np.pi/2+np.arccos(Rxy/dis):
      #print("GRB is not earth occulted for "+satname)
      return False
    else:
      #print("GRB is earth occulted for "+satname)
      return True
  
  

def isSAA(datetime: Time) -> bool:
    """Checks whether astrosat is in SAA at a given time

    :param datetime: Time
    :type datetime: Time
    :return: Whether in SAA
    :rtype: bool
    """
    satellite = updateActive()
    satpos=fsatpos(satellite, datetime)

    saa=pd.read_csv(astrosat_txt,delimiter=',').to_numpy()

    ref=[90,satpos["lon"]]
    n=len(saa)
    x0=satpos["lat"]
    y0=satpos["lon"]
    def di(x,y):
      z=y*(ref[0]-x0)+x*(y0-ref[1])+(ref[1]*x0-ref[0]*y0)
      return z
    def findlat(a,b):
      z=((satpos["lon"]-a[1])*(a[0]-b[0])/(a[1]-b[1]))+a[0]
      return z
    c=0
    
    for i in range (0,n-1):
      if np.sign(di(saa[i][0],saa[i][1]))!=np.sign(di(saa[i+1][0],saa[i+1][1])):
          a=[saa[i][0],saa[i][1]]
          b=[saa[i+1][0],saa[i+1][1]]
          if findlat(a,b)>=satpos["lat"]:
              c=c+1
    if c%2==1:
      #print(satname+" is in SAA")
      return True
    else:
      #print(satname+" is not in SAA")
      return False

def updateActive():
    """
    Update active.txt with the latest data. Needs to be done every hour or so because the server will block you if you make too many attempts.
    """
    #download active.txt
    if not exists(lastQueryTimeFile):
        with open(lastQueryTimeFile, 'w') as fl:
            print("lastAsimovQueryTime.txt did not exist before, creating")
            # Set a default first time. Setting it to be 20 Jan 2023 midnight
            fl.write("2023-01-20T00:00:00")

    
    
    with open(lastQueryTimeFile, 'r') as fl:
        tstart = Time(fl.readline().strip(), format='isot') - TimeDelta(60, format='sec') 

    # Redownload only if 1 hour has passed since last fetch
    if (Time.now() - tstart > TimeDelta(60*60, format='sec')):
        print("New fetch")
        active_url = 'https://celestrak.org/NORAD/elements/gp.php?GROUP=active&FORMAT=tle'
        r = requests.get(active_url)
        with open(active_txt,'wb') as f:
          f.write(r.content)
        with open(lastQueryTimeFile, 'w') as fl:
            fl.write(Time.now().isot)
    satellites = load.tle_file(active_txt,reload=True)    
    by_name = {sat.name: sat for sat in satellites}
    return by_name["ASTROSAT"]



def saaandeo(datetime,ra, dec): 
    """Give SAA and EO values together

    :param datetime: _description_
    :type datetime: _type_
    :param grbrd: _description_
    :type grbrd: _type_
    :return: _description_
    :rtype: _type_
    """
    insaa = isSAA(datetime)
    eo = isEO(datetime,ra, dec)
    return eo,insaa

def make_disc_from_coords(ra, dec, radius,NSIDE,NPIX):
    vec = hp.ang2vec(np.pi/2-np.deg2rad(dec), np.deg2rad(ra))
    disc = hp.query_disc(nside=NSIDE, vec = vec, radius=radius)
    new_skymap = np.zeros(NPIX)
    new_skymap[disc]= 1
    return new_skymap

def visualize(datetime,ra, dec,NSIDE=64, figSavePath=None):
    """Create the mollweide plot for the event

    :param datetime: Time
    :type datetime: Time
    :param ra: RA
    :type ra: float
    :param dec: Dec
    :type dec: float
    :param figSavePath: Path where to save the created plot, defaults to None. If None then the image is shown on the screen and not saved
    :type figSavePath: string, optional
    :return: Tuple: Figure, whether in EO, whether in SAA
    """
    sat = updateActive()
    NPIX = hp.nside2npix(NSIDE)

    insaa = isSAA(datetime)
    eo = isEO(datetime,ra, dec)
    satpos = fsatpos(sat, datetime)
    rdearth = ([(1*satpos["ra"])%360,-satpos["dec"]])
    ang = np.arcsin((R_earth.value/1000)/satpos["dist"])
    disc1 = make_disc_from_coords(rdearth[0],rdearth[1],ang,NSIDE,NPIX)
    addtora=(360+satpos["lon"])%360-180/12*satpos["ra"]

    shadow_angle=np.arcsin((R_earth.value/1000)/(650+R_earth.value/1000))
    shadow_disc = make_disc_from_coords((ra+180+addtora+360)%360,-dec,shadow_angle,NSIDE,NPIX)

    col=['C0','C2','C3','m','C5','C1']
    satlist=['ASTROSAT','SWIFT','GECAM-A','GECAM-B','FGRST (GLAST)','HXMT (HUIYAN)']
    col1=['Blue','Green','Red','Cyan','Magenta','Yellow','Black']


    # Used for creating another plot, not very helpful

    #figblank=plt.figure(figsize=(10.5,6))
    #axblank=plt.axes(projection='astro degrees mollweide')
    #axblank.plot(grbrd[0],grbrd[1],'r+',transform=axblank.get_transform('world'),label='GRB')
    #plt.xlabel("RA (in degrees)")
    #plt.ylabel("Dec (in degrees)")
    #axblank.legend()
    #axblank.grid()
    #plt.title("Sky map")
    #blank_img_name = "Blank_"+session_id+dot_png
    ## plt.show()
    ## figblank.savefig(os.path.join(home, folders, blank_img_name),transparent=True)

    #label="ASTROSAT"

    ## figsat=plt.figure(figsize = (10.5,6))
    ## plt.imshow(figblank)
    ## axsat=plt.axes(projection='astro degrees mollweide')
    #axblank.contourf_hpx(disc1, levels=[0.5, 1.5], colors=[col[0]], alpha=0.3)
    #  #cs=ax.contourf_hpx(disc1[i], levels=[0.5, 1.5], colors=[col[i]], alpha=0.2)
    #if eo == False and insaa == False:
    #    axblank.plot(180/12*satpos["ra"],satpos["dec"],col[0]+'o',transform=axblank.get_transform('world'),label=label)
    #    #ax.plot(180/12*satpos[i].ra,satpos[i].dec,col[satlist.index(satar[i].satname)]+'o',transform=ax.get_transform('world'),label=satar[i].satname)
    #else:
    #    axblank.plot(180/12*satpos["ra"],satpos["dec"],col[0]+'^',transform=axblank.get_transform('world'),label=label)

    #axblank.legend(loc=(-0.15,0.06))
    #plt.axis("off")
    #transparent_img_name = label+"_"+session_id+dot_png
    #  # figsat.savefig(os.path.join(home, folders,transparent_img_name), transparent=True)
    #plt.show()

    fig2=plt.figure(figsize = (10.5,6))
    data = plt.imread(base_path + 'Earth_Map_Background.png')

    ax0 = fig2.add_subplot(111)
    ax0.imshow(data)
    ax0.axis("off")

    ax1 = fig2.add_subplot(111, projection='geo degrees mollweide', label="polar")
    ax1.set_facecolor("None")

    cs=ax1.contourf_hpx(shadow_disc, levels=[0.5, 1.5], colors='grey', alpha=0.7)

    label = "ASTROSAT"
    saa=pd.read_csv(astrosat_txt,delimiter=',').to_numpy()
    ax1.plot(np.transpose(saa)[1],np.transpose(saa)[0],col[0],transform=ax1.get_transform('world'))
    if eo==False and insaa==False:
        ax1.plot((360+satpos["lon"])%360,satpos["lat"],col[0]+'o',transform=ax1.get_transform('world'),label=label)
    else:
        ax1.plot((360+satpos["lon"])%360,satpos["lat"],col[0]+'^',transform=ax1.get_transform('world'),label=label)
    plt.xlabel("Longitude (in degrees)")
    plt.ylabel("Latitude (in degrees)")
    ax1.legend()
    ax1.grid()
    plt.title("Earth map")
    if figSavePath is not None:
        fig2.savefig(figSavePath ,transparent=False)
    else:
        plt.show()
    plt.close(fig2)
    return fig2,eo,insaa
  
if __name__ == "__main__":
    print("Running asimov for the present time")
    dt = Time.now()
    # DateTime=[dt.ymdhms.year,dt.ymdhms.month,dt.ymdhms.day,dt.ymdhms.hour,dt.ymdhms.minute,dt.ymdhms.second]
    print(visualize(dt, 10, 0))
