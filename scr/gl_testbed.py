#!/usr/bin/env python3

#
# Tool for comparison of gl postprocessing output 
# Ulf Andrae, SMHI, 2020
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

def expand_par_list(dict,list,levels,lvt,tri=0) :

 i = len(dict)-1

 for par in list :
  for lev in levels :
   i += 1
   dict[i] = {}
   dict[i]['par'] = par
   dict[i]['lev'] = lev
   dict[i]['tol'] = lvt
   dict[i]['tri'] = tri

 return dict

###########################################################
###########################################################
###########################################################

def gen_all() :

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
  print("\n","Parameter summary (name,levtype,leve,tri):")
  for x in postp_sp :
    print('   {0:10} {1:20} {2:8} {3:5}'.format(
          postp_sp[x]['par'],
          postp_sp[x]['tol'],
          postp_sp[x]['lev'],
          postp_sp[x]['tri']))

 return postp_sp

###########################################################
###########################################################
###########################################################

def gen_namelist(sp,n,outfile='undef') :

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
    namelist.append(outfile)
 
   i +=1
   namelist.append(' pppkey({0})%shortname=\'{1}\','.format(i,sp[cnt]['par']))
   namelist.append(' pppkey({0})%level={1},'.format(i,sp[cnt]['lev']))
   namelist.append(' pppkey({0})%levtype=\'{1}\','.format(i,sp[cnt]['tol']))
   namelist.append(' pppkey({0})%tri={1},'.format(i,sp[cnt]['tri']))
 namelist.append('/')
 #print(" generate namelist for:",outfile,i)

 return namelist,j

###########################################################
###########################################################
###########################################################

def print_namelist(namelist,i) :

 dir  = "gl_testbed_"+str(i)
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

def run_gl(binpath,infile,outfile,logfile) :

 glcmd = [binpath,'-n',outfile,'-p',infile]
 print(" Running:",' '.join(glcmd))
 cmd = subprocess.Popen(glcmd, stdout=subprocess.PIPE)
 cmd_out, cmd_err = cmd.communicate()

 # Decode and filter output
 output = []
 zeros = {}
 log = []
 lines = cmd_out.splitlines()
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

 return output,zeros

###########################################################
###########################################################
###########################################################

def compare_output(output) :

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

 print("\n","Fields with all equal (min,ave,max,stdv,nmiss)")
 for x in z :
   print(" ",x,z[x])

###########################################################
###########################################################
###########################################################

def main(argv) :

 global vlev

 parser = argparse.ArgumentParser(description='Gl testbed for postprocessing of variables')
 parser.add_argument('-f',dest="infile",help='Input file',required=True)
 parser.add_argument('-b',dest="binary",help='Path to binary/binaries',default='undef',required=False)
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

 # Generate all parameters 
 postp_sp = gen_all()
 print("Generated",len(postp_sp),"posts")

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
 namelist_tail = gen_namelist_tail()
 print("Generated",n+5,"namelists with seed",seed)

 # 
 if args.binary != 'undef' : 

  all_output = []
  i=0
  for bin in bins :
    i += 1
    namelist_file = print_namelist(namelist_header+namelist_full+namelist_all+namelist_tail,i)
    output,zeros = run_gl(bin,args.infile,namelist_file,"logfile."+str(i))
    if ( len(zeros) > 0 ) :
     print_equal(zeros)
    all_output += output

  print("\n","Compare output for:",bins)
  compare_output(all_output)

 else :
  print_namelist(namelist_header+namelist_full+namelist_all+namelist_tail,0)

if __name__ == "__main__":
    sys.exit(main(sys.argv))
