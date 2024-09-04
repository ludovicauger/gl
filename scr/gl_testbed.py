#!/usr/bin/env python3

#
# Tool for comparison of gl postprocessing output 
# Ulf Andrae, SMHI, 2020
# Extended to test projection,crop as well as fldextr outputs
# Conor Daly, Met Eireann, 2023
#

import time
import sys
import re
import argparse
import os
import subprocess
import random


# Global constans
global eps,vlev
eps  = 1.e-12
vlev = 1 

###########################################################

def expand_par_list(dict,list,levels,lvt,tri=0,isfa=None,lwrite=None,nnn=None,pid=None) :
 '''
  Expands "list" and "levels" to individual dictionary entries
  along with other gl namelist entries
 '''
 i = len(dict)-1

 for parm in list :
  for lev in levels :
   i += 1
   dict[i] = {}
   if isfa is None:
       dict[i]['par'] = parm
       dict[i]['fan'] = '#'
   else:
       dict[i]['par'] = '#'
       dict[i]['fan'] = parm
   dict[i]['lev'] = lev
   dict[i]['tol'] = lvt
   dict[i]['tri'] = tri
   dict[i]['lwrite'] = lwrite
   dict[i]['nnn'] = nnn
   dict[i]['pid'] = pid

 return dict

###########################################################
###########################################################
###########################################################

def gen_all() :
 '''
  Generates all gl pppkey entries
 '''

 # Some standard values
 eta = 'entireAtmosphere'
 mxw = 'maxWind'
 has = 'heightAboveSea'
 hag = 'heightAboveGround'
 hap = 'heightAboveGroundHighPrecision'
 hbd = 'hybrid'
 pre = 'isobaricInhPa'

 # Parameters with specific leveltypes or similar
 # Parameters not working: sf,icei,probfs,probth

 hag_lvl_0 = ['vis','cape','cin',
              'psct','pstb','pstbc','pscw','prtp']
 hag_tri_4 = ['lhf','tp','tpsolid','snow']
 maxw_par = ['lmxws','maxucol','maxvcol']
 eta_par = ['cb','ct','msca','hti',
            'cat_maxlev','cat_max','cat_b','cat_t',
            'lgt','mld',
            'lmxice','mxicegr','blice','tlice',
            'snow_vint','cwat_vint','ciwc_vint',
            'rain_vint','grpl_vint']

 postp_sp = {}

 postp_sp = expand_par_list(postp_sp,['tcc'],[2,75],hag)
 postp_sp = expand_par_list(postp_sp,['ws','wdir'],[10],hag)
 postp_sp = expand_par_list(postp_sp,['fg'],[10],hag,2)
 postp_sp = expand_par_list(postp_sp,['td'],[2],hag)
 postp_sp = expand_par_list(postp_sp,['icei2'],[150,750,5000],hag)
 postp_sp = expand_par_list(postp_sp,['cat'],[5000,7500],hag)
 postp_sp = expand_par_list(postp_sp,['bvf'],[9144],hag)
 postp_sp = expand_par_list(postp_sp,hag_lvl_0,[0],hag)
 postp_sp = expand_par_list(postp_sp,hag_tri_4,[0],hag,4)
 postp_sp = expand_par_list(postp_sp,maxw_par,[0],mxw)
 postp_sp = expand_par_list(postp_sp,eta_par,[0],eta)
 postp_sp = expand_par_list(postp_sp,['cb38'],[3],hag)
 postp_sp = expand_par_list(postp_sp,['td','w','q','r','tcc','t','pres'],[100,500,5000],hag)
 postp_sp = expand_par_list(postp_sp,['ws','wdir','td','w','r','z'],[1,20,60],hbd)
 postp_sp = expand_par_list(postp_sp,['pres'],[20,60],hbd)
 postp_sp = expand_par_list(postp_sp,['td','w','q','r','t','z','gh'],[100,500,950],pre)
 postp_sp = expand_par_list(postp_sp,['tcc'],[500,950],pre)

 if vlev > 1 :
  formatstr = '   {0:16} {1:10} {2:20} {3:5} {4:3} {5:8} {6:3} {7:3}'
  print("\n","Parameter summary:")
  print(formatstr.format(
  'faname','name','levtype','level','tri','lwrite','nnn','pid'))
  for x in postp_sp :
      sp_fan = postp_sp[x]['fan']
      sp_par = postp_sp[x]['par']
      sp_tol = postp_sp[x]['tol']
      if sp_tol is None:
          sp_tol = '--'
      sp_lev = postp_sp[x]['lev']
      if sp_lev is None:
          sp_lev = '--'
      sp_tri = postp_sp[x]['tri']
      if sp_tri is None:
          sp_tri = '--'
      sp_lwrite = postp_sp[x]['lwrite']
      if sp_lwrite is None:
          sp_lwrite = '--'
      sp_nnn = postp_sp[x]['nnn']
      if sp_nnn is None:
          sp_nnn = '--'
      sp_pid = postp_sp[x]['pid']
      if sp_pid is None:
          sp_pid = '--'
      print(formatstr.format(
          sp_fan,
          sp_par,
          sp_tol,
          sp_lev,
          sp_tri,
          sp_lwrite,
          sp_nnn,
          sp_pid))

 return postp_sp

###########################################################
###########################################################
###########################################################

def gen_musc(rkey=None) :
 '''
  Generates musc gl readkey and pppkey entries
 '''

 # Some standard values
 eta = 'entireAtmosphere'
 mxw = 'maxWind'
 has = 'heightAboveSea'
 hag = 'heightAboveGround'
 hap = 'heightAboveGroundHighPrecision'
 hbd = 'hybrid'
 pre = 'isobaricInhPa'

 # Parameters with specific leveltypes or similar
 # Parameters not working: sf,icei,probfs,probth

 hag_fan_r1 = ['SPECSURFGEOPOTEN','SURFPRESSION']
 hyb_fan_r0 = ['SNNNVERTIC.DIVER',
              'SNNNSNOW',         'SNNNRAIN',
              'SNNNGRAUPEL',      'SNNNTKE',
              'SNNNAEROMMR.SS1',  'SNNNAEROMMR.SS2', 'SNNNAEROMMR.SS3',
              'SNNNAEROMMR.DD1',  'SNNNAEROMMR.DD2', 'SNNNAEROMMR.DD3',
              'SNNNAEROMMR.OM1',  'SNNNAEROMMR.OM2',
              'SNNNAEROMMR.BC1',  'SNNNAEROMMR.BC2', 'SNNNAEROMMR.SU',
              'SNNNAEROMMR.NI1',  'SNNNAEROMMR.NI2', 'SNNNAEROMMR.AM']
 hyb_fan_r1 = ['SNNNWIND.U.PHYS',  'SNNNWIND.V.PHYS',
              'SNNNTEMPERATURE',  'SNNNHUMI.SPECIFI',
              'SNNNPRESS.DEPART', 'SNNNLIQUID_WATER',
              'SNNNSOLID_WATER']
 fan_r0 = ['SURFAEROS.SEA   ', 'SURFAEROS.LAND  ',
           'SURFAEROS.SOOT  ', 'SURFAEROS.DESERT',
           'SURFAEROMMR.SS1 ', 'SURFAEROMMR.SS2 ', 'SURFAEROMMR.SS3 ',
           'SURFAEROMMR.DD1 ', 'SURFAEROMMR.DD2 ', 'SURFAEROMMR.DD3 ',
           'SURFAEROMMR.OM1 ', 'SURFAEROMMR.OM2 ',
           'SURFAEROMMR.BC1 ', 'SURFAEROMMR.BC2 ',
           'SURFAEROMMR.SU  ',
           'SURFA.OF.OZONE  ', 'SURFB.OF.OZONE  ', 'SURFC.OF.OZONE  ',
           'SURFTEMPERATURE ', 'SURFRESERV.NEIGE', 'SURFIND.TERREMER']
 hyb_par_p0_lF = ['ws']
 hyb_fan_p0_lT = ['SNNNFORC001','SNNNFORC002','SNNNFORC003']

 sp = {}


 if rkey is not None:
     sp = expand_par_list(sp,hag_fan_r1,[0],hag,tri=None,nnn=1,isfa=1)
     sp = expand_par_list(sp,hyb_fan_r0,[-1],hbd,tri=None,nnn=0,isfa=1)
     sp = expand_par_list(sp,hyb_fan_r1,[-1],hbd,tri=None,nnn=1,isfa=1)
     sp = expand_par_list(sp,fan_r0,levels=[None],lvt=None,tri=None,nnn=0,isfa=1)
 else:
     sp = expand_par_list(sp,hyb_par_p0_lF,[-1],hbd,pid=32,nnn=0,lwrite='F')
     sp = expand_par_list(sp,hyb_fan_p0_lT,[-1],hbd,isfa=1,nnn=0,lwrite='T')

 if vlev > 1 :
  formatstr = '   {0:16} {1:10} {2:20} {3:5} {4:3} {5:8} {6:3} {7:3}'
  print("\n","Parameter summary:")
  print(formatstr.format(
  'faname','name','levtype','level','tri','lwrite','nnn','pid'))
  for x in sp :
      sp_fan = sp[x]['fan']
      sp_par = sp[x]['par']
      sp_tol = sp[x]['tol']
      if sp_tol is None:
          sp_tol = '--'
      sp_lev = sp[x]['lev']
      if sp_lev is None:
          sp_lev = '--'
      sp_tri = sp[x]['tri']
      if sp_tri is None:
          sp_tri = '--'
      sp_lwrite = sp[x]['lwrite']
      if sp_lwrite is None:
          sp_lwrite = '--'
      sp_nnn = sp[x]['nnn']
      if sp_nnn is None:
          sp_nnn = '--'
      sp_pid = sp[x]['pid']
      if sp_pid is None:
          sp_pid = '--'
      print(formatstr.format(
          sp_fan,
          sp_par,
          sp_tol,
          sp_lev,
          sp_tri,
          sp_lwrite,
          sp_nnn,
          sp_pid))

 return sp


###########################################################
###########################################################
###########################################################

def gen_namelist(sp,n,outfile='undef') :
 '''
  Generates gl namelist flags for pppkey
 '''

 x = [i for i in range(len(sp))]
 random.shuffle(x)

 if outfile == 'undef' :
  rename = True
 else :
  rename = False

 namelist = []
 i=0
 j=0

 for cnt in x :
   if i%n == 0 : 
    if j > 0 :
     #print(" generate namelist for:",outfile,i)
     namelist.append('/')
    i=0
    j += 1
    if rename :
     outfile=" OUTFILE='GL_TESTBED/output_"+str(j)+".grib2',"
    else :
     outfile=" OUTFILE='GL_TESTBED/"+outfile+".grib2',"

    namelist.append('&naminterp')
    namelist.append(" CAPE_VERSION=1,")
    namelist.append(" LWRITE_PPONLY=T,")
    namelist.append(" LMAKEMEAN_OUTPUT=T,")
    namelist.append(" PRINTLEV=2,")
    namelist.append(" INPUT_FORMAT='MEMORY',")
    namelist.append(" OUTPUT_FORMAT='GRIB2',")
    namelist.append(" LIGNORE_DUPLICATES=.TRUE.,")
    namelist.append(outfile)
 
   i +=1
   add_namelist_key(namelist,sp[cnt],i)
 namelist.append('/')
 #print(" generate namelist for:",outfile,i)

 return namelist,j

###########################################################
###########################################################
###########################################################

def add_namelist_key(namelist,key,i,rkey=None) :
    '''
      Converts supplied dictionary key to gl namelist entry
    '''
    keyname = 'pppkey'
    if rkey is not None:
        keyname = 'readkey'
    namelist.append(' {0}({1})%faname=\'{2}\','.format(keyname,i,key['fan']))
    namelist.append(' {0}({1})%shortname=\'{2}\','.format(keyname,i,key['par']))
    if key['lev'] is not None:
        namelist.append(' {0}({1})%level={2},'.format(keyname,i,key['lev']))
    if key['tol'] is not None:
        namelist.append(' {0}({1})%levtype=\'{2}\','.format(keyname,i,key['tol']))
    if key['tri'] is not None:
        namelist.append(' {0}({1})%tri={2},'.format(keyname,i,key['tri']))
    if key['pid'] is not None:
        namelist.append(' {0}({1})%pid={2},'.format(keyname,i,key['pid']))
    if key['lwrite'] is not None:
        namelist.append(' {0}({1})%lwrite={2},'.format(keyname,i,key['lwrite']))
    if key['nnn'] is not None:
        namelist.append(' {0}({1})%nnn={2},'.format(keyname,i,key['nnn']))

    return

###########################################################
###########################################################
###########################################################

def print_namelist(namelist,i,suffix=None) :
 '''
  Prints a generated namelist to file
 '''

 dir  = "gl_testbed_"+str(i)
 if suffix is not None:
     if suffix == "fldextr" and i>0:
         file = dir+"/fldextr.dat"
     else:
         file = "nam_gl_testbed_"+str(i)+"."+str(suffix)
 else:
     file = "nam_gl_testbed_"+str(i)
 
 if not os.path.exists(dir) and i > 0:
    os.mkdir(dir)
 else:
    print(" printed namelist:",file)

 final = []
 for x in namelist :
  y=x.replace("GL_TESTBED",dir)
  final.append(y+'\n')

 f = open(file,'w')
 f.writelines(final)
 f.close()

 return file

###########################################################
###########################################################
###########################################################

def gen_namelist_header(infile) :
 '''
  Generates namelist header and memory to grib
 '''


 header = ["&naminterp",
           " INPUT_FORMAT='FA',",
           " INFILE='"+infile+"',",
           " OUTPUT_FORMAT='MEMORY'",
           "/"]

 fullco = ["&naminterp",
           " INPUT_FORMAT='MEMORY',",
           " OUTPUT_FORMAT='GRIB2'",
           " OUTFILE='GL_TESTBED/fa2grib2.grib2',",
           " LMAKEMEAN_OUTPUT=T,",
           "/",
           "&naminterp",
           " INPUT_FORMAT='MEMORY',",
           " OUTPUT_FORMAT='GRIB1'",
           " OUTFILE='GL_TESTBED/fa2grib1.grib1',",
           " LMAKEMEAN_OUTPUT=T,",
           "/"]


 return header

###########################################################
###########################################################
###########################################################

def gen_namelist_tail() :
 '''
  Generates namelist tail memory to grib and grib 1 <-> 2
 '''

 tail = ["&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTFILE='GL_TESTBED/fa2grib2.grib2',",
         " LMAKEMEAN_OUTPUT=F,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB1'",
         " OUTFILE='GL_TESTBED/fa2grib1.grib1',",
         " LMAKEMEAN_OUTPUT=F,",
         " LCLEAR_MEM=T,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='GRIB2',",
         " OUTPUT_FORMAT='GRIB1'",
         " INFILE='GL_TESTBED/fa2grib2.grib2',",
         " OUTFILE='GL_TESTBED/fa2grib22grib1.grib1',",
         " LMAKEMEAN_OUTPUT=F,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='GRIB1',",
         " OUTPUT_FORMAT='GRIB2'",
         " INFILE='GL_TESTBED/fa2grib1.grib1',",
         " OUTFILE='GL_TESTBED/fa2grib12grib2.grib2',",
         " LMAKEMEAN_OUTPUT=F,",
         "/"]

 return tail

###########################################################
###########################################################
###########################################################

def gen_namelist_subd(geo) :
 '''
  Generates namelist subdomain, projection, crops
 '''

 subd = ["&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTFILE='GL_TESTBED/subdomain_lambert.grib2',",
         " OUTGEO%GRIDTYPE='lambert',",
         " OUTGEO%projlat="+geo['PLAT']+",",
         " OUTGEO%projlat2="+geo['PLAT']+",",
         " OUTGEO%projlon="+geo['PLON']+",",
         " OUTGEO%nlat="+geo['NLAT']+",",
         " OUTGEO%nlon="+geo['NLON']+",",
         " OUTGEO%dlat="+geo['DLAT']+",",
         " OUTGEO%dlon="+geo['DLON']+",",
         " OUTGEO%south="+geo['SOUTH']+",",
         " OUTGEO%west="+geo['WEST']+",",
         " LMAKEMEAN_OUTPUT=F,",
         " LDEMAND_INSIDE=T,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTFILE='GL_TESTBED/subdomain_lambert_outside.grib2',",
         " OUTGEO%GRIDTYPE='lambert',",
         " OUTGEO%projlat="+geo['PLAT']+",",
         " OUTGEO%projlat2="+geo['PLAT']+",",
         " OUTGEO%projlon="+geo['PLON']+",",
         " OUTGEO%nlat="+geo['NLAT']+",",
         " OUTGEO%nlon="+geo['NLON']+",",
         " OUTGEO%dlat="+geo['DLAT']+",",
         " OUTGEO%dlon="+geo['DLON']+",",
         " OUTGEO%south="+geo['SOUTH_OUT']+",",
         " OUTGEO%west="+geo['WEST_OUT']+",",
         " LMAKEMEAN_OUTPUT=T,",
         " LDEMAND_INSIDE=F,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTGEO%GRIDTYPE='rotated_ll',",
         " OUTGEO%nlat="+geo['NLAT']+",",
         " OUTGEO%nlon="+geo['NLON']+",",
         " OUTGEO%dlat=0.022,",
         " OUTGEO%dlon=0.022,",
         " OUTGEO%south="+geo['SOUTH']+",",
         " OUTGEO%west="+geo['WEST']+",",
         " OUTGEO%polat= -37.,",
         " OUTGEO%polon= -8.,",
         " OUTFILE='GL_TESTBED/subdomain_rotatedll.grib2',",
         " LMAKEMEAN_OUTPUT=T,",
         " LDEMAND_INSIDE=F,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTGEO%GRIDTYPE='crop',",
         " OUTGEO%south="+geo['SOUTH']+",",
         " OUTGEO%west="+geo['WEST']+",",
         " OUTGEO%north="+geo['NORTH']+",",
         " OUTGEO%east="+geo['EAST']+",",
         " OUTFILE='GL_TESTBED/subdomain_crop.grib2',",
         " LMAKEMEAN_OUTPUT=T,",
         " LDEMAND_INSIDE=T,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTGEO%GRIDTYPE='crop',",
         " OUTGEO%dlat="+geo['DLAT']+",",
         " OUTGEO%dlon="+geo['DLON']+",",
         " OUTGEO%south="+geo['SOUTH_OUT']+",",
         " OUTGEO%west="+geo['WEST_OUT']+",",
         " OUTGEO%north="+geo['NORTH']+",",
         " OUTGEO%east="+geo['EAST']+",",
         " OUTFILE='GL_TESTBED/subdomain_crop_outside.grib2',",
         " LMAKEMEAN_OUTPUT=T,",
         " LDEMAND_INSIDE=F,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTGEO%GRIDTYPE='crop',",
         " OUTGEO%dlat="+geo['DLAT_DOWN']+",",
         " OUTGEO%dlon="+geo['DLON_DOWN']+",",
         " OUTFILE='GL_TESTBED/subdomain_downscale.grib2',",
         " LMAKEMEAN_OUTPUT=T,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTGEO%GRIDTYPE='crop',",
         " OUTGEO%dlat="+geo['DLAT_UP']+",",
         " OUTGEO%dlon="+geo['DLON_UP']+",",
         " OUTFILE='GL_TESTBED/subdomain_upscale.grib2',",
         " LMAKEMEAN_OUTPUT=T,",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " OUTGEO%GRIDTYPE='crop',",
         " OUTGEO%dlat="+geo['DLAT_UP']+",",
         " OUTGEO%dlon="+geo['DLON_UP']+",",
         " OUTFILE='GL_TESTBED/subdomain_upscale_max.grib2',",
         " LMAKEMEAN_OUTPUT=T,",
         " LRESAMPLE=T,",
         " LUPSCALE_TYPE='MAX',",
         "/",
         "&naminterp",
         " INPUT_FORMAT='MEMORY',",
         " OUTPUT_FORMAT='GRIB2'",
         " istart="+geo['ISTART']+",",
         " jstart="+geo['JSTART']+",",
         " istop ="+geo['ISTOP']+",",
         " jstop ="+geo['JSTOP']+",",
         " OUTFILE='GL_TESTBED/subdomain_ij.grib2',",
         " LMAKEMEAN_OUTPUT=T,",
         "/"]

 return subd

###########################################################
###########################################################
###########################################################

def gen_namelist_musc(rk,sp,infile,geo,mode='atm'):
 '''
  Generates musc namelist entries
 '''

 namelist_rk = []
 namelist_sp = []

 musc_head = ["&naminterp",
           " INPUT_FORMAT='FA',",
           " INFILE='"+infile+"',",
           " OUTPUT_FORMAT='MUSC_FORCING_FA'",
           " OUTGEO%GRIDTYPE='regular_ll',",
           " OUTGEO%nlat=1,",
           " OUTGEO%nlon=1,",
           " OUTGEO%nlev=-1,",
           " OUTGEO%dlat="+geo['DLAT']+",",
           " OUTGEO%dlon="+geo['DLON']+",",
           " gplat="+geo['NORTH']+",",
           " gplon="+geo['EAST']+",",
           " ORDER=0"]
 musc_tail = [" LINTERP_FIELD=F,",
              " OUTFILE='GL_TESTBED/muscin_"+mode+".fa',",
              " LCLEAR_MEM=T,",
              " LMAKEMEAN_OUTPUT=T,",
              "/"]

 if mode == 'atm':
     for i in range(len(rk)) :
         add_namelist_key(namelist_rk,rk[i],i+1,rkey=1)
     for i in range(len(sp)) :
         add_namelist_key(namelist_sp,sp[i],i+1)
     musc_head += [" IFORCE              = 11,51,32,"]
 else:
     musc_head += [ " OUTGEO%ARAKAWA='A'," ]

 musc_inout = ["&naminterp",
              " INPUT_FORMAT='FA',",
              " OUTPUT_FORMAT='MUSC_ATM_ASCII'",
              " OUTGEO%GRIDTYPE='#',",
              " INFILE='GL_TESTBED/muscin_"+mode+".fa',",
              " OUTFILE='GL_TESTBED/muscin_"+mode+".asc',",
              "/",
              "&naminterp",
              " INPUT_FORMAT='MUSC_ATM_ASCII',",
              " OUTPUT_FORMAT='MUSC_FORCING_FA'",
              " OUTGEO%GRIDTYPE='#',",
              " INFILE='GL_TESTBED/muscin_"+mode+".asc',",
              " OUTFILE='GL_TESTBED/muscout_"+mode+".fa',",
              "/"]

 return musc_head+namelist_rk+namelist_sp+musc_tail,musc_inout

###########################################################
###########################################################
###########################################################

def gen_namelist_fldextr():
 '''
  Generates fltextr namelist entries
 '''

 fldextrnam = ["&NAMFLD",
               "MODEL  = 3,",
               "EXP    = '.gl_testbed.',",
               "NLEV_T = 11,",
               "PRES_T = 1000.,925.,850.,700.,500.,400., 300.,200.,150.,100., 50.,",
               "LAND_LIMIT = -1.",
               "IS_ANALYSIS=.FALSE.,",
               "SCREEN_LVL_FILE=-1,",
               "FILE_FORMAT='FA'",
               "LIGS=T,",
               "/"]

 return fldextrnam

###########################################################
###########################################################
###########################################################

def get_line_parm(parms,line) :
  '''
   Converts domain_prop outputs to parm/tag
  '''

  for parm in parms:
   if parm in line:
     foo = " ".join(line.split())
     lst = foo.split(" ")
     tag = float("_".join(lst[1:5]))
 #    print("p: l: t: ", parm,tag)
     rtag = round(tag,3)
     itag = int(tag)
     tag = rtag
     if itag == rtag:
         tag = itag
         if parm in ['ELON0','ELONC','ELATC']:
             tag = rtag
     return parm,tag
  return None,None

###########################################################
###########################################################
###########################################################

def get_file_geo(binpath,infile) :
 '''
  Uses domain_prop to derive input file geometry
 '''

 parmlist = ['NDLON','NDGL','NDLUX','NDGUX','ELON0','ELONC','ELATC','EDELX','EDELY','SOUTH','WEST']
 dppath = os.path.dirname(binpath)+'/domain_prop'
 dpcmd = [dppath,'-f','-4JB',infile]
 print(" Running:",' '.join(dpcmd))
 cmd = subprocess.Popen(dpcmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
 cmd_out, cmd_err = cmd.communicate()

 if cmd.returncode != 0:
   print("   Failed!")
 
 # Decode and filter output
 outgeo = {}
 lines  = cmd_out.splitlines()
 if cmd_err is not None:
     lines += cmd_err.splitlines()
 for line in lines :
   tmp = line.decode("utf-8")
   parm,tag = get_line_parm(parmlist,tmp)
   if parm is not None:
       outgeo[parm] = tag

 # domain_prop -LOW_LEFT outputs west,south 
 # as its last two lines
 dpcmd2 = [dppath,'-f','-LOW_LEFT',infile]
 print(" Running:",' '.join(dpcmd2))
 cmd2 = subprocess.Popen(dpcmd2, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
 cmd2_out, cmd2_err = cmd2.communicate()

 if cmd2.returncode != 0:
   print("   Failed!")
 # Decode and filter output
 lines = cmd2_out.splitlines()
 tag = float(lines[-1])
 rtag = round(tag,3)
 itag = int(tag)
 tag = rtag
 if itag == rtag:
     tag = itag
 outgeo['SOUTH'] = tag
 tag = float(lines[-2])
 rtag = round(tag,3)
 itag = int(tag)
 tag = rtag
 if itag == rtag:
     tag = itag
 print("tag, r, i:",tag,rtag,itag)
 outgeo['WEST'] = tag
 print(outgeo)

 return outgeo

###########################################################
###########################################################
###########################################################

def make_test_geo(filegeo) :
 '''
  Uses input file geometry to generate test geometry

  Generates SW coordinates both inside and outside domain
  Generates NW coordinate in centre of domain
  Generates N/D LAT/LON to account for extension zone

  Generates suitable projection coords for projlat/lon etc

 '''

 # params      NDLON   NDLAT  NLON    NLAT    PROJLON LONC    LATC    DLAT    DLON    SOUTH   WEST
 #parmlist = ['NDLON','NDGL','NDLUX','NDGUX','ELON0','ELONC','ELATC','EDELX','EDELY','SOUTH','WEST']
 testgeo = {}

 istart,jstart      = 12,12
 istop,jstop        = max(filegeo['NDLON']-12,istart+4),max(filegeo['NDGL']-12,jstart+4)
 south_in,west_in   = filegeo['SOUTH']+0.1, filegeo['WEST']+0.1
 south,west         = south_in,             west_in
 north,east         = filegeo['ELATC'],     filegeo['ELONC']
 projlat,projlon    = filegeo['ELATC'],     filegeo['ELON0']
 south_out,west_out = filegeo['SOUTH']-0.2, filegeo['WEST']-0.2

 # Make sure south/west in/out are correct
 if south_in < filegeo['SOUTH']:
     south     = south_out
     south_out = south_in
 if west_in < filegeo['WEST']:
     west     = west_out
     west_out = west_in

 nlat,   nlon        = filegeo['NDGUX'],  filegeo['NDLUX']
 dlat,   dlon        = filegeo['EDELX'],  filegeo['EDELY']
 dlat_up,dlon_up     = filegeo['EDELX']*2,filegeo['EDELY']*2
 dlat_down,dlon_down = filegeo['EDELX']/2,filegeo['EDELY']/2


 testgeo['ISTART'],   testgeo['JSTART']    = str(istart),   str(jstart)
 testgeo['ISTOP'],    testgeo['JSTOP']     = str(istop),    str(jstop)
 testgeo['SOUTH'],    testgeo['WEST']      = str(south),    str(west)
 testgeo['NORTH'],    testgeo['EAST']      = str(north),    str(east)
 testgeo['SOUTH_OUT'],testgeo['WEST_OUT']  = str(south_out),str(west_out)
 testgeo['PLAT'],     testgeo['PLON']      = str(projlat),  str(projlon)
 testgeo['NLAT'],     testgeo['NLON']      = str(nlat-4),   str(nlon-4)
 testgeo['DLAT'],     testgeo['DLON']      = str(dlat),     str(dlon)
 testgeo['DLAT_UP'],  testgeo['DLON_UP']   = str(dlat_up),  str(dlon_up)
 testgeo['DLAT_DOWN'],testgeo['DLON_DOWN'] = str(dlat_down),str(dlon_down)
 
 print(testgeo)
 return testgeo
 
###########################################################
###########################################################
###########################################################

def run_gl(binpath,infile,outfile,logfile) :
 '''
  Runs the gl program and captures output.

  Counts zeros and compare values
  Saves program output to logfile

  Returns output, zeros, gl exit code
 '''

 if infile is None:
     glcmd = [binpath,'-n',outfile,'-igd']
 else:
     glcmd = [binpath,'-n',outfile,'-p',infile]
 print(" Running:",' '.join(glcmd))
 cmd = subprocess.Popen(glcmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
 cmd_out, cmd_err = cmd.communicate()

 if cmd.returncode != 0:
   print("   Failed!")
 
 # Decode and filter output
 output = []
 zeros = {}
 log = []
 lines  = cmd_out.splitlines()
 if cmd_err is not None:
     lines += cmd_err.splitlines()
 for line in lines :
   tmp = line.decode("utf-8")
   log.append(tmp+"\n")
   if 'COMP:' in tmp:
     foo = " ".join(tmp.split())
     lst = foo.split(" ")
     tag = "_".join(lst[1:5])
     vals = []
     for x in lst[-5:-1] :
         vals.append(float(x))
     if  sum(vals) == 0.0 or \
        (abs(vals[0]-vals[1])< eps and \
         abs(vals[1]-vals[2])< eps ) :
       zeros[tag] = vals
     vals.append(int(lst[-1]))
     output.append([tag,vals])

 f = open(logfile,'w')
 f.writelines(log)
 f.close()
 
 print(" Output stored in:",logfile)

 return output,zeros,cmd.returncode

###########################################################
###########################################################
###########################################################

def run_fldextr(binpath,infile,outfile,logfile) :
 '''
  Runs the fldextr program and captures output.

  Saves program output to logfile

  Returns output, zeros, gl exit code
 '''

 hm_lib = os.environ['HM_LIB']
 fldir = os.path.dirname(outfile)
 try:
     os.symlink(os.path.abspath(infile),fldir+'/fort.10')
 except:
     print(" link exists: "+infile+" to :",fldir+'/fort.10')
 try:
     os.symlink(os.path.abspath(infile+".sfx"),fldir+'/fort.11')
 except:
     print(" link exists: "+infile+".sfx to :",fldir+'/fort.11')
 try:
     os.symlink(os.path.abspath(infile+".sfx"),fldir+'/fort.12')
 except:
     print(" link exists: "+infile+".sfx to :",fldir+'/fort.11')
 try:
     os.symlink(hm_lib+"/util/gl/scr/allsynop.list",fldir+'/synop.list')
 except:
     print(" link exists: synop.list to :",fldir+'/synop.list')
 try:
     os.symlink(hm_lib+"/util/gl/scr/alltemp.list",fldir+'/temp.list')
 except:
     print(" link exists:  temp.list to :",fldir+'/temp.list')
 flpath = os.path.dirname(binpath)+'/fldextr'
 flcmd = [flpath,'-v']
 print(" Running:",' '.join(flcmd))
 cmd = subprocess.Popen(flcmd, cwd=fldir, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
 cmd_out, cmd_err = cmd.communicate()

 if cmd.returncode != 0:
   print("   Failed!")

 # Decode and filter output
 output = []
 zeros = {}
 log = []
 lines  = cmd_out.splitlines()
 if cmd_err is not None:
     lines += cmd_err.splitlines()
 for line in lines :
   tmp = line.decode("utf-8")
   log.append(tmp+"\n")
 
 f = open(logfile,'w')
 f.writelines(log)
 f.close()
 
 print(" Output stored in:",logfile)

 return output,zeros,cmd.returncode

###########################################################
###########################################################
###########################################################

def compare_output(output) :
 '''
  Compares output for equality.
 '''

 ol = len(output)
 i=0
 d=0
 l=0
 checked = []
 while i < ol :
  if i not in checked :
   (tagi,valsi) = output[i]
   j=i+1
   while j < ol :
    (tagj,valsj) = output[j]
    if tagi == tagj:
     checked.append(j)
     l += 1
     diff = False
     for k, val in enumerate(valsi):
      diff = ( abs(val-valsj[k]) > eps or diff )
     if diff :
       d += 1
       print(tagi)
       print("  ",i,valsi)
       print("  ",j,valsj)
    j += 1
  i += 1
 
 print("  Found",d,"differences out of",l,"possible") 

###########################################################
###########################################################
###########################################################

def print_equal(z) :
 '''
      Just print out the supplied fields
 '''

 print("\n","Fields with all equal (min,ave,max,stdv,nmiss)")
 for x in z :
   print(" ",x,z[x])

###########################################################
###########################################################
###########################################################

def run_md5(thisfile) :
    '''
      Runs the md5sum program and captures output.

      Returns md5sum
    '''
    md5cmd = ['md5sum',thisfile]

    #print(" Running:",' '.join(md5cmd))
    cmd = subprocess.Popen(md5cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    cmd_out, cmd_err = cmd.communicate()

    if cmd.returncode != 0:
        print("   Failed!")

    lines  = cmd_out.splitlines()
    if cmd_err is not None:
        lines += cmd_err.splitlines()
    for line in lines :
        tmp = line.decode("utf-8")
        foo = " ".join(tmp.split())
        lst = foo.split(" ")
        mdsum = lst[0]

    return mdsum

###########################################################
###########################################################
###########################################################

def run_cmp(file1,file2) :
    '''
      Runs the cmp program and captures output.

      Returns cmp exit code
    '''

    cmpcmd = ['cmp','-i','132600:132600',file1,file2]

    #print(" Running:",' '.join(cmpcmd))
    cmd = subprocess.Popen(cmpcmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    cmd_out, cmd_err = cmd.communicate()

    if cmd.returncode != 0:
        print("   Failed!")

    return cmd.returncode

###########################################################
###########################################################
###########################################################

def compare_file(file1,file2,isfa=None) :
    '''
      compares file1 with file2 using md5sum

      Detects a file ending in 'fa' or flagged by isfa
      and uses cmp command instead of md5sum

      Returns differ,missing
    '''

    pfile1 = os.path.basename(file1)
    pfile2 = os.path.basename(file2)
    fstat = "differ"
    mstat = 0

    if not os.path.isfile(file1):
        pfile1 = "--Missing--"
        fstat  = "missing" 
        mstat = 1
    if not os.path.isfile(file2):
        pfile2 = "--Missing--"
        mstat = 1
        fstat  = "missing" 

    #print("file ext: ",file1[-2:])
    # FA files include a timestamp so md5sum will never match
    # instead use cmp -i <SKIP>
    if isfa is not None:
        rstat = run_cmp(file1,file2)
        if rstat == 0:
            fstat = "equal"
    elif file1[-2:] == "fa":
        rstat = run_cmp(file1,file2)
        if rstat == 0:
            fstat = "equal"
    else:
        md1 = None
        md2 = None

        if os.path.isfile(file1):
            md1 = run_md5(file1)

        if os.path.isfile(file2):
            md2 = run_md5(file2)

        if md1 != md2:
            rstat = 1
        else:
            fstat = "equal"
            rstat = 0

    print("{:<14} {:<35} {:<20}".format("Files "+fstat+":", pfile1 , pfile2))
    return rstat,mstat


###########################################################
###########################################################
###########################################################

def compare_dirs(dir1,dir2) :
    '''
      compares dir1 with dir2

      counts differences or missing files

      returns differ,missing,count
    '''
    import glob

    fcount = 0
    mcount = 0
    dcount = 0

    print("")
    print("-----")
    print("{:<14} {:<35} {:<20}".format("Comparing:",dir1+"/",dir2+"/"))
    print("")
    if not os.path.isdir(dir1):
        print("Compare directory ",dir1," does not exist")
        return None
    if not os.path.isdir(dir2):
        print("Compare directory ",dir2," does not exist")
        return None

    filelistall  = glob.glob(dir1+"/*grib*")
    filelistex   = glob.glob(dir1+"/output_*grib*")
    # Filter out 'output_xxx.grib*' as these are only in dir1
    filelist  = list(set(filelistall) - set(filelistex))
    filelist += glob.glob(dir1+"/*fa")
    filelist += glob.glob(dir1+"/*asc")
    filelist += glob.glob(dir1+"/vfld*")
    for name in filelist:
        #print(name)
        f1 = name
        f2 = dir2+"/"+os.path.basename(f1)
        differ,missing = compare_file(f1,f2)
        fcount += 1
        mcount += missing
        if missing == 0:
            dcount += differ

    print("")
    print("differ / missing / count  --  ",dcount,"/",mcount,"/",fcount)

    return dcount,fcount

###########################################################
###########################################################
###########################################################

def main(argv) :
 '''
      Runs a series of tests on the gl program.

      Runs a self-consistency check if only one binary is supplied.

      Runs cross checks if more than one binary is supplied.
 '''

 global vlev

 parser = argparse.ArgumentParser(description='Gl testbed for postprocessing of variables')
 parser.add_argument('-f',dest="infile",help='Input file',default=None,required=False)
 parser.add_argument('-m',dest="musc_mode",help='Musc file type (atm,sfx,clim)',default=None,required=False)
 parser.add_argument('-fx',dest="fldextr",help='Do fldextr test', nargs='?', default=None,const='fldextr',required=False)
 parser.add_argument('-b',dest="binary",help='Path to binary/binaries',default='undef',required=False)
 parser.add_argument('-d',dest="dryrun",help='Dry run, do not run gl', nargs='?', default=False,const=True,required=False)
 parser.add_argument('-c',dest="comparedirs",type=int,help='Compare <n> existing output directories, do not run gl', default=1,required=False)
 parser.add_argument('-n',dest="ntasks",help='Tasks per namelist loop',default=0,required=False)
 parser.add_argument('-v',dest="vlev",help='Change verbosity level [0-2]',default=1,required=False)

 if len(argv) == 1:
        parser.print_help()
        sys.exit(1)

 args = parser.parse_args()
 bins = args.binary.split(":")
 nbins = len(bins)
 vlev = int(args.vlev)

 if vlev > 0 :
  print("\n","Argument summary:")
  print("  Ntasks   :",args.ntasks)
  print("  Binaries :",args.binary)
  print("  Infile   :",args.infile,"\n")
  if args.musc_mode is not None:
      print("  Musc mode:",args.musc_mode,"\n")
  if args.fldextr is not None:
      print("  fldextr mode:",args.fldextr,"\n")

 # Compare only existing dirs
 if args.comparedirs>1:
    dirbase = "gl_testbed_"
    for d1 in range(1,args.comparedirs+1):
     for d in range(d1+1,args.comparedirs+1):
         compare_dirs(dirbase+str(d1),dirbase+str(d))
    sys.exit()

 if args.infile is None:
     print("You need to supply an inputfile")
     sys.exit(1)

 # Get the file geometry
 file_geo = get_file_geo(bins[0],args.infile)
 test_geo = make_test_geo(file_geo)

 # Generate all parameters 
 postp_sp = gen_all()
 print("Generated",len(postp_sp),"posts")
 musc_rk = gen_musc(rkey=1)
 print("Generated",len(musc_rk),"musc reads")
 musc_sp = gen_musc()
 print("Generated",len(musc_sp),"musc posts")

 # Generate the namelists
 seed = int(time.time())
 random.seed(seed)
 namelist_header=gen_namelist_header(args.infile)
 namelist_full,n= gen_namelist(postp_sp,1000,'reference')
 if ( int(args.ntasks) > 0 and nbins < 2 ) :
  namelist_all,n = gen_namelist(postp_sp,int(args.ntasks))
 else :
  namelist_all = []
  n = 0
 namelist_subd = gen_namelist_subd(geo=test_geo)
 if args.musc_mode is not None:
     namelist_musc,namelist_musc_inout = gen_namelist_musc(musc_rk,musc_sp,args.infile,geo=test_geo,mode=args.musc_mode)
 if args.fldextr is not None:
     namelist_fldextr = gen_namelist_fldextr()
 namelist_tail = gen_namelist_tail()
 print("Generated",n+5,"namelists with seed",seed)

 # Dryrun, unset args.binary
 if args.dryrun:
     args.binary = 'undef' 
 # 
 if args.binary != 'undef' : 

  all_output = []
  i=0
  lfail=False
  for bin in bins :
    i += 1
    if args.musc_mode is not None:
        namelist_file = print_namelist(namelist_musc,i,args.musc_mode)
        output,zeros,ret = run_gl(bin,None,namelist_file,"logfile."+str(i)+"."+args.musc_mode)
        namelist_file = print_namelist(namelist_musc_inout,i,args.musc_mode+"_inout")
        output,zeros,ret = run_gl(bin,None,namelist_file,"logfile."+str(i)+"."+args.musc_mode+"_inout")
    elif args.fldextr is not None:
        namelist_file = print_namelist(namelist_fldextr,i,args.fldextr)
        output,zeros,ret = run_fldextr(bin,args.infile,namelist_file,"logfile."+str(i)+"."+args.fldextr)
    else:
        if nbins > 1:
            namelist_file = print_namelist(namelist_header+namelist_full+namelist_all+namelist_subd+namelist_tail,i)
        else:
            namelist_file = print_namelist(namelist_header+namelist_full+namelist_all+namelist_tail,i)
        output,zeros,ret = run_gl(bin,args.infile,namelist_file,"logfile."+str(i))
    lfail = lfail or ret != 0
    if ( len(zeros) > 0 ) :
     print_equal(zeros)
    all_output += output

  print("\n","Compare output for:",bins)
  compare_output(all_output)
  
  # Compare existing dirs
  dirbase = "gl_testbed_"
  for d1 in range(1,nbins):
   for d in range(d1+1,nbins+1):
       compare_dirs(dirbase+str(d1),dirbase+str(d))

  if lfail:
   print("\n","gl failed ... ABORT")
   sys.exit(1)

 else :
    if args.fldextr is not None:
        print_namelist(namelist_fldextr,0,args.fldextr)
    elif args.musc_mode is not None:
        print_namelist(namelist_musc,0,args.musc_mode)
        print_namelist(namelist_musc_inout,0,args.musc_mode+"_inout")
    else:
        print_namelist(namelist_header+namelist_full+namelist_all+namelist_subd+namelist_tail,0)

if __name__ == "__main__":
    sys.exit(main(sys.argv))
