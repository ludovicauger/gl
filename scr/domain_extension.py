#!/usr/bin/env python2.7

import netCDF4 as nc
import eccodes as ec
import yaml
from pyproj import Proj
import numpy as np
import sys
import os
from argparse import ArgumentParser
from datetime import datetime,timedelta
import calendar
try:
    from scipy.interpolate import NearestNDInterpolator
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    CAN_INTERPOLATE = True
except:
    CAN_INTERPOLATE = False



class variable():

    def __init__(self,fname,par,lev,typ,tri):
        self.fname=fname
        self.par=par
        self.lev=lev
        self.typ=typ
        self.tri=tri
        #print("Constructed variable ",self.fname,self.par,self.lev,self.typ,self.tri)

    def read_field(self,readTime):
        geography = ["bitmapPresent",
                     "Nx",
                     "Ny",
                     "latitudeOfFirstGridPointInDegrees",
                     "longitudeOfFirstGridPointInDegrees",
                     "LoVInDegrees",
                     "DxInMetres",
                     "DyInMetres",
                     "iScansNegatively",
                     "jScansPositively",
                     "jPointsAreConsecutive",
                     "Latin1InDegrees",
                     "LaDInDegrees",
                     "Latin2InDegrees",
                     "latitudeOfSouthernPoleInDegrees",
                     "longitudeOfSouthernPoleInDegrees",
                     "gridType"
        ]

        if self.fname == None or not os.path.isfile(self.fname):
            print("The file "+str(self.fname)+" does not exist!")
            sys.exit(1)

        found=False
        #print("Reading file: "+self.fname)
        f = open(self.fname, "r")
        while 1:
            gid = ec.codes_grib_new_from_file(f)
            if gid is None:
                break


            par = ec.codes_get(gid, "indicatorOfParameter")
            lev = ec.codes_get(gid, "level")
            typ = ec.codes_get(gid, "indicatorOfTypeOfLevel")
            tri = ec.codes_get(gid, "timeRangeIndicator")

            #print("Search::", par, lev, typ, tri)
            if self.par == par and self.lev == lev and self.typ == typ and self.tri == tri:
                found=True
                #print("Found:", self.par, self.lev, self.typ, self.tri)
                geo = {}
                for key in geography:
                    try:
                        geo.update({key: ec.codes_get(gid, key)})
                    except ec.CodesInternalError as err:
                        print('Error with key="%s" : %s' % (key, err.msg))

                #print('There are %d values, average is %f, min is %f, max is %f' % (
                #    ec.codes_get_size(gid, 'values'),
                #    ec.codes_get(gid, 'average'),
                #    ec.codes_get(gid, 'min'),
                #    ec.codes_get(gid, 'max')
                #))

                # Date/time
                if readTime:
                  d=ec.codes_get(gid,"validityDate")
                  t=ec.codes_get(gid,"validityTime")
                  h=int(t)/100
                  m=0
                  if h != 0: m=t%h
                  s=(h*3600)+(m*60)
                  print s
                  print h
                  print m
                  date=datetime.strptime(str(d),"%Y%m%d")
                  time=timedelta(seconds=s)
                  dt=date+time
                else:
                    dt=None

                # Missing values
                mv=None
                try:
                    mv=ec.codes_get(gid,"missingValue")
                except:
                    print("Field does not contain missing values")
                if geo["gridType"].lower() == "lambert":
                    values = ec.codes_get_values(gid)
                    nx = geo["Nx"]
                    ny = geo["Ny"]

                    lonCenter = geo["LoVInDegrees"]
                    latCenter = geo["LaDInDegrees"]
                    latRef = geo["Latin2InDegrees"]
                    lon0 = geo["longitudeOfFirstGridPointInDegrees"]
                    lat0 = geo["latitudeOfFirstGridPointInDegrees"]
                    dx = geo["DxInMetres"]
                    dy = geo["DyInMetres"]

                    proj4_string = "+proj=lcc +lat_0=" + str(latCenter) + " +lon_0=" + str(lonCenter) + " +lat_1=" + str(
                    latRef) + " +lat_2=" + str(latRef) + " +no_defs +units=m +R=6.371e+06"
                    proj4 = Proj(proj4_string)

                    x0, y0 = proj4(lon0, lat0)
                    x0 = int(round(x0))
                    y0 = int(round(y0))
                    field = np.empty([nx, ny])
                    lons = np.empty([nx, ny])
                    lats = np.empty([nx, ny])
                    X = np.arange(x0, x0 + (nx * dx), dx)
                    Y = np.arange(y0, y0 + (ny * dy), dy)
                    ii = 0
                    for j in range(0, ny):
                        for i in range(0, nx):
                            field[i, j] = values[ii]
                            lons[i, j], lats[i, j] = proj4(X[i], Y[j], inverse=True)
                            #print i,j,lons[i, j], lats[i, j],field[i,j]
                            ii = ii + 1

                    if mv is not None:
                        field[field==mv]=np.nan
                    ec.codes_release(gid)
                    f.close()

                    return(lons, lats)
                else:
                    print(geo["gridType"] + " not implemented yet!")


            ec.codes_release(gid)
        f.close()


class subDomain():

    def __init__(self,file):
        self.file=file
        sdf = nc.Dataset(self.file, "r")
        proj=''.join(sdf.variables["GRID_TYPE"][:])
        proj=proj.rstrip()
        self.interpolated=False
        self.grid_points=None
        #print ":"+proj+":"
        if proj == "CONF PROJ":
            xx=sdf.variables["XX"][:,:]
            yy=sdf.variables["YY"][:,:]
            lat0=sdf.variables["LAT0"][:]
            lon0=sdf.variables["LON0"][:]
            rpk=sdf.variables["RPK"][:]
            beta=sdf.variables["BETA"][:]
            latori=sdf.variables["LATORI"][:]
            lonori=sdf.variables["LONORI"][:]
            imax=int(sdf.variables["IMAX"][:])
            jmax=int(sdf.variables["JMAX"][:])

            # Set longitudes and latitudes based on this information
            self.X=np.empty([imax])
            self.Y=np.empty([jmax])
            for i in range(0,imax):
                self.X[i]=xx[0][i]
            for j in range(0,jmax):
                self.Y[j]=yy[j][0]

            self.nx=imax
            self.ny=jmax
             
            self.proj=ccrs.LambertConformal(central_longitude=lonori, central_latitude=latori,standard_parallels=[lat0])
            g0 = ccrs.Geodetic()
            self.lons=np.empty([self.nx,self.ny])
            self.lats=np.empty([self.nx,self.ny])
            for i in range(0,imax):
                for j in range(0,jmax):
                    lon, lat = g0.transform_point(self.X[i],self.Y[j], self.proj)
                    self.lons[i,j]=lon
                    self.lats[i,j]=lat
                    #print(i, j, self.X[i], self.Y[j], self.lons[i,j], self.lats[i,j])
        else:
            print("Projection "+proj+" not implemented yet")
            exit(3)


parser = ArgumentParser(description="Find domain extension")
parser.add_argument('input',type=str, help="Input grib file")
parser.add_argument('par', type=int, help="indicatorOfParameter")
parser.add_argument('-lev',type=int, help="levelNo",default=0)
parser.add_argument('-typ',type=str, help="typeOfLevel",default="sfc")
parser.add_argument('-tri',type=int, help="timeRangeIndicator",default=0)
parser.add_argument('--sdf', type=str, default=None, help="NetCDF offline file defining the sub-domain to interpolate to",nargs="?")
args = parser.parse_args(sys.argv[1:])

subdomain=None
if args.sdf != None:
    if CAN_INTERPOLATE:
        subdomain = subDomain(args.sdf)
        lons = subdomain.lons
        lats = subdomain.lats
    else:
        print("You can not interpolate!")
        exit(1)

#print(args.par,args.lev,args.typ,args.tri)
if args.sdf == None:
    gribvar=variable(args.input,args.par,args.lev,args.typ,args.tri)
    lons,lats=gribvar.read_field(False)

#print lons
#print lats

print int(np.min(lats))
print int(np.min(lons))
print int(np.max(lats))
print int(np.max(lons))
