# --------------------------------------------------------------------------------------
# This MetPy script is used to extract minimization information from log files on ECFS 
# and to save them in json files
#
# 
# 20101207 P. Poli original code
# 20120830 P. Poli updated to extract also JO/n
# 20120919 P. Laloyaux updated to generate json file for minimization diagnostics
# 20121011 P. Laloyaux modified to be used in a ERA-20C experiment
# --------------------------------------------------------------------------------------
#
# Execution:
#
# python2.7 extract_min_diag.py $EXPVER $ERAPRODUCTS $TMPDIR $INITIME $BASETIME
# For example:
# python2.7 extract_min_diag.py 1673 /scratch/er/erpl/monitor /scratch/er/erpl/ 1899010100 1899013100 
#
# where $EXPVER      : number of experiment
#       $ERAPRODUCTS : directory to save the json file
#       $TMPDIR      : temporary directory (currently not used)
#       $INITIME     : starting date of the considered time interval 
#       $BASETIME    : finishing date of the considered time interval 
#
# the log files will be stored in ec:/ERAS/era20c/$EXPVER 


from MetPy import *
from pylab import *
import datetime
import copy
import math
import sys
import os   
import tarfile
import shutil
 
sys.path.append("/home/er/erpl/Python") 
import simplejson as json


########################################
# FUNCTIONS USED TO PRODUCE JSON FILES #
########################################

def parse_file(file_name,dict_name,occurrence,marker,marker_pos,marker_bis,marker_pos_bis,label,info_pos):
# AUTHOR 
# P. Laloyaux - 19/09/12 
#
# GOAL
# Generate/update a dictionary with diagnostic information extracted from a log file
#
# INPUT
# file_name      : name of the log file
# dict_name      : existing dictionary or empty dictionary (i.e. dict_name={})
# occurrence     : occurrence of marker  
# marker         : word used to retrieve the diagnostic information
# marker_pos     : position of marker on its line (start at 0)
# marker_bis     : second word used to retrieve the diagnostic information (on the same line than marker)
# marker_pos_bis : position of marker_bis on its line
# label          : label used in the dictionary for the diagnostic information 
# info_pos       : position of the diagnostic information on the line of the marker
#
# OUTPUT
# dict_name  : the dictionary is updated with the diagnostic information
#
# EXAMPLE
# Assuming that the following line is somewhere on file_name
# GREPCOST - ITER,SIM,JO,JB,JC,JQ,JP  999 999   2976.39       1818.36       452.51       0.00       379.09
# To retrieve the value of JB, one can execute 
# parse_file(file_name,dict,1,'GREPCOST',0,'999',4,'JB_FINAL',6)

    f = open(file_name, 'r')
    count=0 # count the occurrence of the marker
    for line in f:   
        tab=line.split() # split each word of the line in a list      
        if len(tab)>marker_pos and tab[marker_pos]==marker and tab[marker_pos_bis]==marker_bis: # if the markers are found on the right places
            count=count+1
            if count==occurrence: # if it is the good occurrence for the first marker
                dict_name[label]=tab[info_pos] # the diactionary is updated
                break
    f.close()
       

def create_json(file_name,save_name):
# AUTHOR 
# P. Laloyaux - 19/09/12 
#
# GOAL
# Create a json file based on information extracted from an optimization log file
#
# INPUT
# file_name  : name of the log file
# save_name  : name of the json file
  
    dict={}

    # Initial value of Jo function (only active observations)
    parse_file(file_name,dict,1,'Jo',0,'Global',1,'Jo_initial',4)
    # Initial value of Jo function divided by the number of observations (only active observations)
    parse_file(file_name,dict,1,'Jo',0,'Global',1,'Jo/n_initial',5)
    # Final value of Jo function (only active observations)
    parse_file(file_name,dict,3,'Jo',0,'Global',1,'Jo_final',4)
    # Final value of Jo function divided by the number of observations (only active observations)
    parse_file(file_name,dict,3,'Jo',0,'Global',1,'Jo/n_final',5)
    # Number of active observations
    parse_file(file_name,dict,1,'Jo',0,'Global',1,'observations',3)
    # Number of performed iterations
    parse_file(file_name,dict,1,'performed:',3,'iterations',2,'iterations',4)
    # Maximum allowed number of iterations
    parse_file(file_name,dict,1,'Maximum',0,'allowed',1,'max_iterations',5)
    # Minimum allowed number of iterations
    parse_file(file_name,dict,1,'Minimum',0,'allowed',1,'min_iterations',5)
    # Ratio final/initial gradient norm
    parse_file(file_name,dict,1,'final/initial',1,'gradient',2,'ratio_gradient',5)
    # unbal ps
    parse_file(file_name,dict,1,'ps',1,'unbal',0,'unbal_ps',3)
    # total ps
    parse_file(file_name,dict,1,'ps',1,'total',0,'total_ps',3)
    # GREPCOST initial: ITER = 0
    parse_file(file_name,dict,1,'GREPCOST',0,'0',4,'JO_INIT',5)
    parse_file(file_name,dict,1,'GREPCOST',0,'0',4,'JB_INIT',6)
    parse_file(file_name,dict,1,'GREPCOST',0,'0',4,'JC_INIT',7)
    parse_file(file_name,dict,1,'GREPCOST',0,'0',4,'JP_INIT',9)
    # GREPCOST final: ITER = 999
    parse_file(file_name,dict,1,'GREPCOST',0,'999',4,'JO_FINAL',5)
    parse_file(file_name,dict,1,'GREPCOST',0,'999',4,'JB_FINAL',6)
    parse_file(file_name,dict,1,'GREPCOST',0,'999',4,'JC_FINAL',7)
    parse_file(file_name,dict,1,'GREPCOST',0,'999',4,'JP_FINAL',9)
    # Standard deviation temperature profile
    os.system("awk /' Vor '/,/'---- Set up '/ "+file_name+" > temp.out")
    T=[]
    f = open('temp.out', 'r')
    for line in f:
        tab=line.split()
        if tab[0]!='Vor' and tab[0]!='----':
            T.append(tab[5])

    # if the array has been found
    if len(T)>0:
        dict['T']=T
    os.system("rm -f temp.out")
        
    
    print '\nDictionary created from: '+file_name
    for key, value in dict.items():
        print key+" = ", value
    

    # create the json file 
    json.dump(dict,open(save_name,"w"))
    print 'Saved in json file: '+save_name+'\n'


###################################
# BEGINING OF EXTRACT_MIN_DIAG.PY #
###################################

# path information
experiment_id=sys.argv[1]
rootdir=sys.argv[2]+"/"+experiment_id+"/"
workdir=rootdir+"min_diag/data"
tmpdir=sys.argv[3]

print "Path information:"
print "  rootdir :"+rootdir
print "  workdir :"+workdir
print "  tmpdir :"+tmpdir


# parameters to retrieve the relevant diagnostic information
# ----------------------------------------------------------
# generic name of the considered files
ifslist={'4dvar':['ifsmin','ifsmin','ifstraj','ifstraj','ifstraj']}
# paths to each of them
roots={'4dvar':['control/4dvar/uptraj_0/','control/4dvar/uptraj_1/','control/4dvar/uptraj_0/','control/4dvar/uptraj_1/','control/4dvar/']}
# label for the creation of json files
label={'4dvar':['uptraj_0_ifsmin','uptraj_1_ifsmin','uptraj_0_ifstraj','uptraj_1_ifstraj','ifstraj']}
# number of browsed files
nmon={'4dvar':5}
jobs=sorted(nmon.keys())
missing_file_list = workdir+"/missing_file_list"

hours=['00'];
cutoff = "";
yyyy_old = ''



initime=sys.argv[4]
basetime=sys.argv[5]
initime=str(initime)[0:8]
basetime=str(basetime)[0:8]

# interval of time
d = DateSequence(initime,basetime)
print "Date sequence:"
print "  From "+initime+" to "+basetime

os.chdir(workdir)

# first make a list of missing json files:
dates_to_do=[]
for date in d: 
    yyyymm = str(date)[0:6]
    yyyy = str(date)[0:4]
    dd = str(date)[6:8]

    lalreadydone=True
    for variab in jobs:
        for jmon in range(nmon[variab]):
            for hour in hours :
                listing_save = workdir+'/'+yyyy+'/minimization_'+str(date)+'_'+label[variab][jmon]+'.json' 
                lalreadydone=lalreadydone and os.path.exists(listing_save)
    if (not lalreadydone):
        dates_to_do.append(date)


print "Date to do"
print " ",dates_to_do

# now split this list in series of 30 files:
ndates_per_ecp=10
my_long_list=[]; my_long_list1=[]
idate=0

if len(dates_to_do) > 0 :
    yyyyold=str(dates_to_do[0])[0:4]
    yyyymmold=str(dates_to_do[0])[0:6]
    yyyymmdold=str(dates_to_do[0])[0:7]

for date in dates_to_do:
        yyyy = str(date)[0:4]
        yyyymm = str(date)[0:6]
        yyyymmd = str(date)[0:7]        
        if idate==ndates_per_ecp or yyyy<>yyyyold or yyyymmd<>yyyymmdold:
                my_long_list.append(my_long_list1)
                my_long_list1=[]
                idate=0
        my_long_list1.append(date)
        yyyyold=copy.copy(yyyy)
        yyyymmold=copy.copy(yyyymm)
        yyyymmdold=copy.copy(yyyymmd)        
        idate+=1
if my_long_list1<>[]:
        my_long_list.append(my_long_list1)

print "Splitted list of dates"
print " ",my_long_list


# then go through each series of dates, make the ECFS copy and generate the related json files
for my_long_list1 in my_long_list:
        
        date0=my_long_list1[0]
        yyyymm = str(date0)[0:6]
        yyyy = str(date0)[0:4]

        ddmask=str(date0)[6:7]+'['+(','.join([str(date)[7:8] for date in my_long_list1]))+']'
        datemask=yyyymm+ddmask 
        # store json files per year
        if (yyyy_old == '' or yyyy != yyyy_old):            
            yyyy_old = yyyy
            if not os.path.exists(workdir+'/'+yyyy):
                os.makedirs(workdir+'/'+yyyy)        
        os.chdir(workdir+'/'+yyyy)


        fnames=[]; ecfs_fnames=dict()
        
        fname0="main."+datemask+".tgz"
        ecfs_fname0 = "ec:/ERAS/era20c/"+experiment_id+"/log/an/"+fname0
        # ECFS copy       
        for date in my_long_list1:
            fname="main."+str(date)+".tgz"
            fnames.append(fname)
            ecfs_fnames[fname]="ec:/ERAS/era20c/"+experiment_id+"/log/an/"+fname       
        try:
            ECFScopy(ecfs_fname0,'.')
        except:
            for fname in fnames:
                try:
                    ECFScopy(ecfs_fnames[fname],'.',options=['-o'])
                except:
                    onemore=1

        # check the availibility of the archives
        lecp_worked=dict()
        for fname in fnames:
            lecp_worked[fname]=os.path.exists(fname)
            
        # loop on the archive files
        idate=0
        for fname in fnames:
			
            date = my_long_list1[idate]
            print '\n'
            print '****  '+str(date)+'  ****'
            print '\n'

            yyyy = str(date)[0:4]
            if lecp_worked[fname]:
                tar = tarfile.open(fname,'r')
                
            # loop on the analysis times
            for hour in hours:
                # loop on the tasks (e.g. 4dvar)
                for variab in jobs: 
                    # loop on the outer iterations
                    for jmon in range(nmon[variab]):

                        tar_root = './'+hour+cutoff+'/an/'+roots[variab][jmon]
                        print "tar_root = "+tar_root

                        lmissing_file=True
                        if lecp_worked[fname]:
                            ifs_version = None
                            tarnames=[tarinfo.name for tarinfo in tar]
                            for smstryno in range(1,10):
                                s_smstryno=str(smstryno)
                                if tar_root+ifslist[variab][jmon]+'.'+s_smstryno in tarnames:
                                    ifs_version = s_smstryno
                            lmissing_file=ifs_version is None
                        if lmissing_file: # file is missing, record the problem
                            print "missing file ",tar_root+ifslist[variab][jmon]
                            os.system("date"+" >> "+missing_file_list)
                            os.system("echo "+tar_root+ifslist[variab][jmon]+" missing for "+str(date)+" >> "+missing_file_list)
                        else:	
                            # Outputs of the ifsmin task are stored in:
                            # ifsmin.1
                            # or
                            # ifsmin.1 and ifsmin.1.NODE.001_01
                            # if ifsmin.1.NODE.001_01 exists, then it contains all the useful information for minimization diagnostics
                            try :
                                extract_name = tar_root+ifslist[variab][jmon]+'.'+ifs_version+".NODE.001_01"
                                tar.getmember(extract_name)
                            except :
                                extract_name = tar_root+ifslist[variab][jmon]+'.'+ifs_version
                                tar.getmember(extract_name)                                
                            print "extracting information from: "+extract_name
                            # the relevant files are extracted in the working directory
                            tar.extract(extract_name)
                            # create the json file in the directory of the year
                            create_json(extract_name,'./minimization_'+str(date)+'_'+label[variab][jmon]+'.json')
                                
            if lecp_worked[fname]:
                tar.close()
                # remove the directory used to extract the files from the archives
                os.system("rm -rf 00")
                os.remove(fname)


            # go to the next day
            idate=idate+1
        
        
