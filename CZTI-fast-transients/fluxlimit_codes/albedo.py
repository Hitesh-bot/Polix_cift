#!/home/czti/miniconda3/bin/python3.7

from astropy.coordinates import SkyCoord
import numpy as np
from astropy import units as u
from astropy.table import Table
from matplotlib import pyplot as plt
import argparse
import healpy as hp
#import ligo.skymap.plot
from astropy import constants as con
from astropy.coordinates import SphericalRepresentation
from matplotlib.backends.backend_pdf import PdfPages


def create_all_sky_grid():

    '''Creates all sky grid with the given ra and dec values. Basically\
        this pixelates the earth so that we can filter out points on earth\
            for which we have both source and czt visibilty.'''

    dec = np.linspace(-90., 90., 361)
    ra = np.linspace(0., 360., 721)
    gr_ra, gr_dec = np.meshgrid(ra, dec)
    all_sky = SkyCoord(gr_ra, gr_dec, frame='gcrs', unit='deg')
    return all_sky


def get_pos_ang(args):

    '''Reads the Angles.txt file and gets the nominal czt pointing, source\
        and czt cooridnates in gcrs frame and earth coordiates in astrosat\
            frame'''

    tab = Table.read(args.tab, format='ascii')

    czt_ra = tab[tab['Parameter'] == 'Nominal CZTI RA']['Value'][0]
    czt_dec = tab[tab['Parameter'] == 'Nominal CZTI Dec']['Value'][0]
    nom_czt_ra = ''.join(np.char.split(czt_ra, ' ').all()[0:3])
    nom_czt_dec = ''.join(np.char.split(czt_dec, ' ').all()[0:3])
    nom_czt = SkyCoord(nom_czt_ra+' '+nom_czt_dec, frame='gcrs')

    trans_ra = tab[tab['Parameter'] == 'Transient RA']['Value'][0]
    trans_dec = tab[tab['Parameter'] == 'Transient Dec']['Value'][0]
    src_ra = ''.join(np.char.split(trans_ra, ' ').all()[0:3])
    src_dec = ''.join(np.char.split(trans_dec, ' ').all()[0:3])
    src = SkyCoord(src_ra+' '+src_dec, frame='gcrs')

    ex = float(tab[tab['Parameter'] == 'Earth_x']['Value'][0].split(' ')[0])
    ey = float(tab[tab['Parameter'] == 'Earth_y']['Value'][0].split(' ')[0])
    ez = float(tab[tab['Parameter'] == 'Earth_z']['Value'][0].split(' ')[0])
    earth = SkyCoord(ex, ey, ez, frame='gcrs', representation_type='cartesian', unit='km')
    astrosat = SkyCoord(-ex, -ey, -ez, frame='gcrs', representation_type='cartesian', unit='km')
    return nom_czt, src, astrosat, earth


def visibility_check(src, all_sky):
    mask = (abs(all_sky.separation(src).value)) <= 90.

    return all_sky[mask]


def visibility_check_czt(astrosat, all_sky):
    vis_src_czt = []

    czt_vec = astrosat.cartesian
    czt_dis = czt_vec.norm().value
    czt_unit_vec = (czt_vec/czt_dis)*u.m

    earth_radius = con.R_earth.to(u.km).value
    occult_angle = np.arcsin(earth_radius/czt_dis)
    earth_center_angle = np.pi/2 - occult_angle

    grid_pnt = all_sky.cartesian*u.m
    dot_product = czt_unit_vec.dot(grid_pnt).value
    angle = np.arccos(dot_product)
    mask = angle <= earth_center_angle

    return all_sky[mask]


def filter_dec(src, all_sky, astrosat):

    src_dec = src.dec.degree
    czt_dec = astrosat.spherical.lat.degree

    min_dec = np.min([src_dec, czt_dec])
    max_dec = np.max([src_dec, czt_dec])

    mask = (all_sky.dec.degree > min_dec) & (all_sky.dec.degree < max_dec)

    return all_sky[mask]


def get_ref_vec(vec_in, unit_norm_vec):

    ''' We have r = 2(d.n)n - d for specular reflection where r, n, d\
        are unit vectors for reflection, normal and incident vectors\
            This gives n = (r + d)/np.sqrt(1 + cos(r.d))'''

    ref_vec = 2*(vec_in.dot(unit_norm_vec).value)*unit_norm_vec - vec_in
    return ref_vec


def get_spec_refl(src, astrosat, vis_czt_earth):

    unit_vec_in = src.cartesian*u.m

    raduis_vec = vis_czt_earth.cartesian*con.R_earth
    czt_vec = astrosat.cartesian
    vec_out = czt_vec - raduis_vec
    mag_vec_out = vec_out.norm().value
    unit_vec_out = vec_out/mag_vec_out

    unit_normal_vec = vis_czt_earth.cartesian*u.m

    req_vec_out = get_ref_vec(unit_vec_in, unit_normal_vec)
    err = req_vec_out.dot(unit_vec_out).value
    err[err < -1] = -1
    err[err > 1] = 1

    err_angle = np.rad2deg(np.arccos(err))

    refl_point = unit_normal_vec[np.argmin(err_angle)]
    spec_refl_point = refl_point.represent_as(SphericalRepresentation)

    ra = spec_refl_point.lon.degree
    dec = spec_refl_point.lat.degree
    return ra, dec, np.min(err_angle)


def gen_hp_disc(ra, dec, nside=1024, rad=1):

    center = hp.ang2vec(np.pi/2 - np.deg2rad(dec), np.deg2rad(ra))
    radius = np.deg2rad(rad)
    hp_disc = hp.query_disc(nside, center, radius)
    hp_disc_ang = hp.pix2ang(nside, hp_disc)

    dec = np.pi/2 - hp_disc_ang[0]
    ra = hp_disc_ang[1]

    grid = SkyCoord(ra=ra, dec=dec, frame='gcrs', unit='rad')
    return grid


def earth2czt(ra, dec, earth):
    earth_vec = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, distance=con.R_earth, frame='gcrs')
    czt_vec_cart = earth_vec.cartesian + earth.cartesian
    czt_vec = czt_vec_cart.represent_as(SphericalRepresentation)

    czt_ra = czt_vec.lon.degree
    czt_dec = czt_vec.lat.degree

    return czt_ra, czt_dec


def check(src, astrosat, ref_pnt):
    in_ang = src.separation(ref_pnt).degree
    out_vec = astrosat.cartesian - ref_pnt.cartesian
    out_vec_ang = SkyCoord(out_vec, representation_type='cartesian', frame='gcrs')
    out_ang = out_vec_ang.separation(ref_pnt).degree

    print("\n The incident and reflected angles at this specular reflected points are i={i} and r={r}".format(i=np.round(in_ang, 3), r=np.round(out_ang, 3)))
    return None


def gen_healpix_map(grid, nside=128):
    h = np.zeros(hp.nside2npix(nside))
    for pnt in grid:
        theta = np.pi/2 - pnt.dec.radian
        phi = pnt.ra.radian
        ipix = hp.ang2pix(nside, theta, phi)
        h[ipix] = 1
    return h


def main_plot(src_map, czt_map, czt_src_map, plotfile, nside=128):
    plt.clf()
    ax = plt.axes(projection='astro hours mollweide')
    ax.imshow_hpx(np.zeros(hp.nside2npix(nside)), cmap='cylon')
    ax.contourf_hpx(czt_src_map, levels=[0.01, 10], colors=['g'], alpha=1)
    ax.contourf_hpx(src_map, levels=[0.01, 10], colors=['y'], alpha=0.5)
    ax.contourf_hpx(czt_map, levels=[0.01, 10], colors=['b'], alpha=0.5)
    ax.set_title('Angular geometry of Source, Earth and CZTI')
    ax.grid(color='gray')
    plotfile.savefig()
    return None


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description='Code used to find the\
        earth reflection of a transient')

    parser.add_argument("tab", help='Table of all the angles (nominal\
        czt pinting, and angle with respect to it. Like the output of \
            All_angles.py')
    parser.add_argument("--out", help='Name to be appended to output file',\
        default='skymap')

    args = parser.parse_args()

    # Open plotfile
    plotfile = PdfPages(args.out+'.pdf')

    # Reads the input Angles.txt file and gets the relevant coordinates
    print("\n Reading the input file and extracting the relevant coordinates")
    czt_nom, src, astrosat, earth = get_pos_ang(args)

    # Creates all sky grid
    print("\n Pixelating the Earth grid")
    all_sky = create_all_sky_grid()

    # Creates a visibility mask and extracts the points that are visible to
    # the source
    print("\n Selecting the gridpoints visible to the source")
    vis_earth = visibility_check(src, all_sky)

    # Creates a visibility mask and extracts the points that are visible to
    # czt
    # vis_czt = visibility_check_czt(astrosat, all_sky)

    # Creates a visibility mask and extracts the points that are visible to
    # czt of those which are visile to source
    print("\n Selecting the gridpoints visible to the source and czt")
    vis_czt_earth = visibility_check_czt(astrosat, vis_earth)
    if len(vis_czt_earth) < 1:
        print("No common visible patch for source and CZT")
        raise SystemExit

    # Eliminate the grid points that aren't inside the cone of czt and src

    final_grd = filter_dec(src, vis_czt_earth, astrosat)

    # Calculate the specular reflection point
    print("\n Estimating the specular reflection point")

    ra, dec, min_err = get_spec_refl(src, astrosat, final_grd)
    print("\n The RA and Dec of specular reflection point in earth frame are ra={ra} and dec={dec} with an error of {e} deg".format(ra=np.round(ra, 3), dec=np.round(dec, 3), e=np.round(min_err, 3)))

    for i in range(5):
        vic = gen_hp_disc(ra, dec, rad=2/(2**i))
        ra, dec, min_err = get_spec_refl(src, astrosat, vic)
        print("\n Iteration {i} -- ra={ra} and dec={dec} with an error of {e} deg".format(i=i, ra=np.round(ra, 3), dec=np.round(dec, 3), e=np.round(min_err, 3)))

    print("\n The RA and Dec of iterated specular reflection point in earth frame are ra={ra} and dec={dec} with an error of {e} deg".format(ra=np.round(ra, 3), dec=np.round(dec, 3), e=np.round(min_err, 3)))

    # Calculating the specular reflection point in CZT frame
    czt_ra, czt_dec = earth2czt(ra, dec, earth)
    print("\n The RA and Dec of specular reflection point in CZT frame are ra={ra} and dec={dec}".format(ra=np.round(czt_ra, 3), dec=np.round(czt_dec, 3)))

    check(src, astrosat, SkyCoord(ra=ra*u.deg, dec=dec*u.deg, distance=con.R_earth, frame='gcrs')) 
    '''
    # Generates healpix maps for the repective grids
    src_map = gen_healpix_map(vis_earth)
    czt_map = gen_healpix_map(vis_czt)
    czt_src_map = gen_healpix_map(vis_czt_earth)

    # Plot the skymap using ligo.skymap
    main_plot(src_map, czt_map, czt_src_map, ra, dec, plotfile)
    '''
    plotfile.close()
