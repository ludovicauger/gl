#!/usr/bin/env python
#  #[ documentation
   #  #]
#  #[ imported modules
import os, string, sys
from StringIO import StringIO

num_args   = len(sys.argv)
if ( (num_args< 2) or (num_args > 4)    ):
    print "Usage ./convert_orbfile <orbpre file name>"
    os._exit(1)

File_ORBPRE="AE_OPER_MPL_ORBPRE_20160306T140000_20160313T150000_0001.EEF"
File_ORBPRE=sys.argv[1]

Fileo="tmp"

Tags = ["count",
        "Absolute_Orbit",
        "UTC",
        "X",
        "Y",
        "Z",
        "VX",
        "VY",
        "VZ"]


def stripblanks(File,Fileo):
   #  #[
   rmifexists(Fileo)
   fd = open(Fileo,'a')
   for Line in file(File):
     Lineo=string.lstrip(Line)
     fd.write(Lineo)
   fd.close()
   #  #]

def checkfilenames(File, Filenames, Entries):
   #  #[
   i=0
   j=0
   Filet="tmp"
   os.system("grep  Filename " + File + " > " + Filet)
   for Line in file(Filet):
#     print i,j
     if (i == Entries[j]-1): 
#       print ">>>",i,j,Line.find(Filenames[i])
       if (Line.find(Filenames[i]) == -1):
         print " File name ", i+1 , "does not contain " + Filenames[i]
       else:
         print " File name ", i+1 , "contains " + Filenames[i]
       j=j+1
     i=i+1
#   os.system("rm tmp")
   #  #]

def comparefiles(File1,File2):
   #  #[
   iok=1
   fd = open(File2,'r')
   print "Product " + File2
   for Line1 in file(File1):
     Line2=fd.readline()
     if (not(Line1 == Line2)):
       print "Reference:"+Line1
       print "Product  :"+Line2
       iok=0
   fd.close()
   if (iok == 1):
     print "No discrepancies"
   return iok
   #  #]

def rmifexists(File):
   #  #[
   if (os.path.exists(File)):
     Command="rm " + File
     os.system(Command)
   return File
   #  #]

def ConvertTags(File,Tags,Ext):
   #  #[
   print "Processing " + File
   Filei=File+".tmp0"
   File1=File+".tmp1"
   File2=File+".tmp2"
   Fileo=File+"."+Ext
   rmifexists(Filei)
   rmifexists(File1)
   rmifexists(File2)
   rmifexists(Fileo)
   Tag0="List_of_OSVs"
   Command="grep count " + File + " > " + File2
   os.system(Command)
   Command="./stripparm3.sh " + File2 + " " + Tag0 + " " + File2
   os.system(Command)
   Command="cat " + File + " >> " + Filei
   os.system(Command)
   Command="./stripparm2.sh " + Filei + " " + File1
   os.system(Command)
   for Tag in Tags:
     Command="./stripparm1.sh " + File1 + " " + Tag + " " + File2
     os.system(Command)
   stripblanks(File2,Fileo)
   os.system("rm *tmp*")
   return Fileo
   #  #]

ResFile=ConvertTags(File_ORBPRE,Tags,"CONV")
