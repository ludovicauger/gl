#!/usr/bin/env python2.7

import eccodes as ec
from pyproj import Proj
import numpy as np
import sys
import os
from argparse import ArgumentParser
from datetime import datetime,timedelta
import calendar

try:
    import netCDF4 as nc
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
        print("Constructed variable ", self.fname, self.par, self.lev, self.typ, self.tri)

    def read_field(self,sdf,readTime):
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

        print("Reading file: "+self.fname)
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
                print("Found:", self.par, self.lev, self.typ, self.tri)
                geo = {}
                for key in geography:
                    try:
                        geo.update({key: ec.codes_get(gid, key)})
                    except ec.CodesInternalError as err:
                        print('Error with key="%s" : %s' % (key, err.msg))

                print('There are %d values, average is %f, min is %f, max is %f' % (
                    ec.codes_get_size(gid, 'values'),
                    ec.codes_get(gid, 'average'),
                    ec.codes_get(gid, 'min'),
                    ec.codes_get(gid, 'max')
                ))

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
                    #print geo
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
                    #print proj4_string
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
                            field[i][j] = values[ii]
                            lons[i][j], lats[i][j] = proj4(X[i], Y[j], inverse=True)
                            #print i,j,X[i],Y[j],lons[i][j],lats[i][j],field[i][j]
                            ii = ii + 1

                    if mv is not None:
                        field[field==mv]=np.nan
                    ec.codes_release(gid)
                    f.close()

                    # Do interpolation
                    if sdf != None:
                        if CAN_INTERPOLATE:
                            lons, lats, X, Y, field = sdf.interpolateField(lons,lats,field)
                        else:
                            print("Can not interpolate!")
                            exit(1)

                    return(lons, lats, X,Y,dt,field)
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


    def interpolateField(self, lons, lats, fieldIn):

        dim_x = lons.shape[0]
        dim_y = lats.shape[1]

        if not self.interpolated:
            self.interpolated=True
            lons_vec = np.reshape(lons, dim_x * dim_y)
            lats_vec = np.reshape(lats, dim_x * dim_y)

            #values_vec = np.reshape(fieldIn, dim_x * dim_y)
            values_vec = np.arange(dim_x * dim_y)

            print("Interpolating..." + str(dim_x * dim_y) + " points")
            points = (lons_vec, lats_vec)
            interpolator = NearestNDInterpolator(points, values_vec)

            self.grid_points = np.empty([self.nx, self.ny])
            for i in range(0, self.nx):
                for j in range(0, self.ny):
                    ii=int(interpolator(self.lons[i][j], self.lats[i][j]))

                    max_distance=4000.
                    dist = self.distance(self.lons[i][j],self.lats[i][j], lons_vec[ii], lats_vec[ii])
                    if dist.max() > max_distance:
                        print("Point is too far away from nearest point: " + str(dist.max()) + " Max distance=" + str(max_distance))
                        exit(3)
                    self.grid_points[i][j]=ii

        # Setting values
        print("Setting interpolated values")
        field=np.empty([self.nx, self.ny])
        fieldIn = np.reshape(fieldIn,(dim_x * dim_y))
        for i in range(0, self.nx):
            for j in range(0, self.ny):
                ii=int(self.grid_points[i][j])
                field[i][j]=fieldIn[ii]

        return self.lons, self.lats, self.X, self.Y, field

    def distance(self,lon1, lat1, lon2, lat2):
        """
        Computes the great circle distance between two points using the
        haversine formula. Values can be vectors.
        """
        # Convert from degrees to radians
        pi = 3.14159265
        lon1 = lon1 * 2 * pi / 360
        lat1 = lat1 * 2 * pi / 360
        lon2 = lon2 * 2 * pi / 360
        lat2 = lat2 * 2 * pi / 360
        dlon = lon2 - lon1
        dlat = lat2 - lat1
        a = np.sin(dlat / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2) ** 2
        c = 2 * np.arcsin(np.sqrt(a))
        distance = 6.367e6 * c
        return distance

parser = ArgumentParser(description="Create first guess file ASCII file for OI from grib")
parser.add_argument('input',type=str, help="Input grib file")
parser.add_argument('-dtg', type=str, default="NA", help="DTG (YYYYMMDDHH)")
parser.add_argument('--type', type=str, default="fg", help="Type of input data",choices=["fg","lsm","clim","sst"])
parser.add_argument('--sdf', type=str, default=None, help="NetCDF offline file defining the sub-domain to interpolate to",nargs="?")
parser.add_argument('--format', type=str, default="ascii", help="Output format",choices=["ascllv","ascii"])
args = parser.parse_args(sys.argv[1:])


readTime=False
# Set variables
if args.type == "fg":
    vars = ["CON_RAIN", "STRAT_RAIN", "CON_SNOW", "STRAT_SNOW", "CLOUDS","EVAP", "EVAPTR","U10M","V10M"]
    readTime = True
elif args.type == "lsm":
    vars=["LSM"]
elif args.type == "clim":
    vars=["SWEC","TSC"]
elif args.type == "sst":
    vars=["SST","SIC"]

if readTime:
    if args.dtg != "NA":
        dtg=datetime.strptime(args.dtg,"%Y%m%d%H")
    else:
        print("You need to define a DTG to use this mode: "+args.type)
        exit(1)

subdomain=None
if args.sdf != None:
    if CAN_INTERPOLATE:
        subdomain = subDomain(args.sdf)
    else:
        print("You can not interpolate!")
        exit(1)

var_data={}
for var in vars:

    #fname,par,lev,typ,tri
    gribvar=None
    if var == "CON_RAIN":
        gribvar=variable(args.input,61,0,"sfc",4)
    elif var == "CON_SNOW":
        gribvar = variable(args.input,185, 0, "sfc", 4)
    elif var == "CLOUDS":
        gribvar = variable(args.input,71, 0, "sfc",0)
    elif var == "EVAP":
        print
        #gribvar = variable(args.input,132, 0,"sfc",0)
    elif var == "EVAPTR":
        print("WARNING: Does not know how to handle this variable:"+var)
    #    gribvar = variable(args.input,, 0, "sfc",0)
    elif var == "SWEC":
        gribvar = variable(args.input,65, 0, "sfc",0)
    elif var == "TSC":
        gribvar = variable(args.input,11, 0, "sfc",0)
    elif var == "LSM":
        gribvar = variable(args.input,81,0, "sfc",0)
    elif var == "SST":
        gribvar = variable(args.input,34,0, "sfc",0)
    elif var == "SIC":
        gribvar = variable(args.input,31,0, "sfc",0)
    elif var == "U10M":
        gribvar = variable(args.input,33,10,"sfc",0)
    elif var == "V10M":
        gribvar = variable(args.input,34,10,"sfc",0)
    else:
        print("Variable "+var+" is assumed to be zero")

    if gribvar != None:
        lons,lats,X,Y,dt,field=gribvar.read_field(subdomain,readTime)
        var_data[var]=field

# Find a defined var
defvar=None
for var in vars:
    if defvar == None and var in var_data:
        defvar=var

# Create file
if args.format == "ascii":
    if args.type == "fg":
        fname="FIRST_GUESS_"+dtg.strftime("%y%m%dH%H")+".DAT"
    elif args.type == "lsm":
        fname = "LSM.DAT"
    elif args.type == "clim":
        fname = "CLIMATE.DAT"
    elif args.type == "sst":
        fname="SST_SIC.DAT"
    else:
        print("File type "+args.type+" not defined")
        exit(1)

    if os.path.exists(fname): os.remove(fname)
    fh=open(fname,"a")
    print fname

    print var_data[defvar]
    print var_data[defvar].shape
    for j in range(0,var_data[defvar].shape[1]):
        for i in range(0,var_data[defvar].shape[0]):
            vals=[]
            for var in vars:
                if var in var_data:
                    val=var_data[var][i][j]
                    vals.append(val)
                else:
                    vals.append(0.)
            vals.append(lons[i][j])
            vals.append(lats[i][j])

            #print str(vals)[1:-1]
            fh.write(str(vals)[1:-1]+"\n")
    fh.close()
elif args.format == "ascllv":
    for var in vars:
        fname=str(var)+".LLV"
        if os.path.exists(fname): os.remove(fname)
        fh=open(fname,"a")
        print fname
        for i in range(0,var_data[defvar].shape[0]):
            for j in range(0,var_data[defvar].shape[1]):
                vals=[]
                if var in var_data:
                    val=var_data[var][i][j]
                    #if args.type == "sst" and val == -9999: break
                else:
                    val=0.
                vals.append(lats[i][j])
                vals.append(lons[i][j])
                vals.append(val)
                fh.write(str(vals)[1:-1]+"\n")
        fh.close()

