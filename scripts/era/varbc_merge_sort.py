#####################################################

# Python script varbc_merge_sort.py

#####################################################

# Documentation
# This script reads VARBC files found under $directory
# (in the form varbc$expver$yyyymmddhh) and breaks down
# the files into time-series by satellite (or other 
# relevant group, such as observable type for
# surface observations).

# This script essentially replaces the two Perl scripts
# varbc_sort.pl and varbc_merge.pl, which were 
# reading VARBC tables read in the IFS 
# minimization job log outputs.

# Usage:
calling_syntax="""
===================================================
		Calling syntax is
python varbc_merge_sort.py -e $EXPVER -d $DIRECTORY
===================================================
"""

# Authors: P. Lopez and P. Poli, ECMWF, March 2011

################################################
# Import external packages
import sys, os, fnmatch, re, copy
# end of import
################################################

################################################
# This functions gets (and checks) script input arguments
def get_args():
	#expver='fi00'; directory='.'; lhelp=False
	try:
		if sys.argv[1]=='-e' and sys.argv[3]=='-d':
			expver=sys.argv[2]
			directory=sys.argv[4]
			lhelp=False
		else:
			lhelp=True
	except:
		lhelp=True
	
	if lhelp:
		print calling_syntax
		raise ValueError('ERROR syntax')
	print "Working on experiment",expver,"in directory",directory
	return [expver,directory]
# end of get_args
################################################

######################################################
# This function returns the list of varbc files inside
# the directory
def get_files(directory,mask):
	files = sorted(os.listdir(directory))
	regex = fnmatch.translate(mask)
	reobj = re.compile(regex)
	listfiles=[file1 for file1 in files if reobj.match(file1)]
	print "Found",len(listfiles),"file(s):"
	for file1 in listfiles:
		print directory+'/'+file1
	return listfiles
# end of get_files
################################################

################################################
# This function reads a VARBC.cycle file and 
# inserts contents into a Python data structure
# This part needs updating if the format of 
# VARBC.cycle files changes.
def read_VARBCcycle_file(file1,yyyymmdd,hhmmss,expver):
		
	# expected strings:
	expected_header='VARBC_cycle.version005'
	string1='ix='; nstring1=len(string1)
	string2='numpreds='; nstring2=len(string2)

	# read contents of file
	try:
		contents=open(file1,mode='r').readlines()
	except:
		raise ValueError('ERROR reading contents of file '+file1)
	
	# check first line is as expected
	firstline=contents[0].lstrip().rstrip()
	if firstline<>expected_header:
		raise ValueError('ERROR incorrect VARBC.cycle version .. expected'+expected_header+' found '+contents[0])
	
	# check second line is as expected
	try:
		secondline=contents[1].lstrip().rstrip()
		[expver_read,yyyymmdd_read,hhmmss_read]=secondline.split(' ')
		if expver_read<>expver:
			raise ValueError('ERROR expected expver '+expver+' found '+expver_read)
		if int(yyyymmdd_read)<>int(yyyymmdd):
			raise ValueError('ERROR expected yyyymmdd '+yyyymmdd+' found '+yyyymmdd_read)
		if int(hhmmss_read)<>int(hhmmss):
			raise ValueError('ERROR expected hhmmss '+hhmmss+' found '+hhmmss_read)
	except:
		raise ValueError('ERROR reading 2nd line of file '+file1)
	
	try:
		# grep number of entries from third line
		thirdline=contents[2].lstrip().rstrip()
		nblocks_expected=int(thirdline.split(' ')[0])
		iline=2; lmode='coefficients'
		# loop over VARBC entries
		nblocks=0; nblocks2=0
		bigstruct={}
		print "Reading",file1
		while iline<len(contents)-1:
			iline+=1; line=contents[iline][:-1]
			if line[:nstring1]==string1:
				varbc_ix=int(line[3:])
				if lmode=='coefficients':
					# coefficients section
					nblocks+=1
					bigstruct[varbc_ix]={}
					# reading class
					iline+=1; line=contents[iline][:-1]
					bigstruct[varbc_ix]['vclass']=line[len('class='):]
					# reading key
					iline+=1; line=contents[iline][:-1]
					bigstruct[varbc_ix]['key']=line[len('key='):]
					# reading label
					iline+=1; line=contents[iline][:-1]
					bigstruct[varbc_ix]['label']=line[len('label='):]
					# reading ndata
					iline+=1; line=contents[iline][:-1]
					# reading npred
					iline+=1; line=contents[iline][:-1]
					bigstruct[varbc_ix]['npred']=int(line[len('npred='):])
					# reading precds
					iline+=1; line=contents[iline][:-1]
					bigstruct[varbc_ix]['predcs']=[int(x) for x in line[len('predcs='):].split(' ') if x <>'']
					# reading param0
					iline+=1; line=contents[iline][:-1]
					bigstruct[varbc_ix]['param0']=[float(x) for x in line[len('param0='):].split(' ') if x <>'']
					# reading params
					iline+=1; line=contents[iline][:-1]
					# reading hstgrm
					iline+=1; line=contents[iline][:-1]
					hstgrm=[int(x) for x in line[len('hstgrm='):].split(' ') if x <>'']
					bigstruct[varbc_ix]['ndata']=sum(hstgrm)
				else:
					lread_pred=max(bigstruct[varbc_ix]['predcs'])>0
					# predictors section
					nblocks2+=1
					# reading predxcnt
					iline+=1; line=contents[iline][:-1]
					if lread_pred:
						bigstruct[varbc_ix]['predxcnt']=[int(x) for x in line[len('predxcnt='):].split(' ') if x <>'']
					# reading predmean
					iline+=1; line=contents[iline][:-1]
					if lread_pred:
						bigstruct[varbc_ix]['predmean']=[float(x) for x in line[len('predmean='):].split(' ') if x <>'']
					# reading predxcov
					iline+=1; line=contents[iline][:-1]
					if lread_pred:
						bigstruct[varbc_ix]['predxcov']=[float(x) for x in line[len('predxcov='):].split(' ') if x <>'']
			elif line[:nstring2]==string2:
				lmode='predictors'
			else:
				raise ValueError('ERROR Unexpected entry... in file... expected "ix=", found "'+line+'"')
		if nblocks<>nblocks_expected or nblocks2<>nblocks_expected:
			raise ValueError('ERROR expected '+str(nblocks_expected)+' blocks, found '+str(nblocks)+' blocks of coefficients and '+str(nblocks2)+' blocks of predictors')
	except:
		raise ValueError('ERROR reading file '+file1)
	
	return bigstruct
# end of read_VARBCcycle_file
################################################
satid_names={1:'ERS-1',2:'ERS-2',3:'METOP-B',4:'METOP-A',41:'CHAMP',50:'METEOSAT-3',51:'METEOSAT-4',52:'METEOSAT-5',53:'METEOSAT-6',54:'METEOSAT-7',55:'METEOSAT-8',56:'METEOSAT-9',59:'METEOSAT-2',60:'ENVISAT',120:'ADEOS-I',171:'MTSAT-1R',172:'MTSAT-2',200:'NOAA-8',201:'NOAA-9',202:'NOAA-10',203:'NOAA-11',204:'NOAA-12',205:'NOAA-14',206:'NOAA-15',207:'NOAA-16',208:'NOAA-17',209:'NOAA-18',222:'EOS-Aqua',223:'NOAA-19',224:'NPP',240:'DMSP F-7',241:'DMSP F-8',242:'DMSP F-9',243:'DMSP F-10',244:'DMSP F-11',245:'DMSP F-12',246:'DMSP F-13',247:'DMSP F-14',248:'DMSP F-15',249:'DMSP F-16',250:'GOES-6',251:'GOES-7',252:'GOES-8',253:'GOES-9',254:'GOES-10',255:'GOES-11',256:'GOES-12',257:'GOES-13',259:'GOES-15',281:'QuikSCAT',282:'TRMM',283:'CORIOLIS 1',285:'DMSP F-17',286:'DMSP F-18',321:'METEOR-3',520:'FY-3',702:'NOAA-2',703:'NOAA-3',704:'NOAA-4',705:'NOAA-5',706:'NOAA-6',707:'NOAA-7',708:'TIROS-N',722:'GRACE-A',740:'COSMIC-1',741:'COSMIC-2',742:'COSMIC-3',743:'COSMIC-4',744:'COSMIC-5',745:'COSMIC-6',767:'NIMBUS-7',782:'EARTHPROBE',783:'EOS-Terra',784:'EOS-Aqua',785:'EOS-Aura'}
sensor_names={0:'HIRS',1:'MSU',2:'SSU',3:'AMSU-A',4:'AMSU-B',6:'SSMI',7:'VTPR1',8:'VTPR2',9:'TMI',10:'SSMIS',11:'AIRS',15:'MHS',16:'IASI',17:'AMSRE',20:'METEOSAT',21:'MSG',22:'GOESIMG',24:'MTSATIMG',25:'VISSR',29:'MSG_HR',30:'WINDSAT',40:'MWTS',41:'MWHS',161:'MIPAS',170:'GOME',172:'GOMOS',174:'MERIS',175:'SCIAMACHY',205:'MVIRI',207:'SEVIRI',220:'GOME-2',363:'SBUV1',386:'MLS-UARS',387:'MLS-AURA',394:'OMI',431:'TOMS',624:'SBUV'} 
varno_names={1:'Z',2:'T',3:'U',4:'V',7:'Q',9:'PWC',11:'TS',29:'H',39:'T2',41:'U10',42:'V10',57:'DZ',58:'H2',110:'PS',111:'DD',112:'FF',119:'Tb',124:'U10amb',125:'V10amb',128:'APD',162:'RO',206:'TO3',185:'GO3',181:'NO2',182:'SO2',183:'SO',184:'HCHO',174:'AOD',186:'CO2',188:'CH4',189:'N2O'}
SYNOPDRIBU_subtype_names={1:'SYNOPNormal',3:'SYNOPLandAuto',9:'SHIP2',11:'SHIP1',13:'SHIPAuto1',19:'SHIPReduced1',21:'DRIBU1',23:'TESAC',110:'GBGPS',140:'METAR',161:'PAOB1',164:'PAOB2',256:'SYNOPHighLevel',257:'SYNOPHiLevAbbrvtd',258:'SYNOPHiLevLandAuto',259:'DRIBU259',260:'SHIPAuto2',261:'SHIPReduced2',262:'SHIP1',263:'SHIP2',264:'DRIBU264',265:'DRIBU265'}

################################################
# This function decodes VARBC keys
# This part needs changing of the definition 
# of VARBC keys changes inside files VARBC.cycle
def decode_group_key(vclass,key):
	if vclass in ['rad','allsky']:
		names=['kbufrid','ksensor','kchannl']
		elms=[int(elm) for elm in key.split(' ') if elm<>'']
		if not (elms[0]) in satid_names:
			satid_names[elms[0]] = str(elms[0])
		if not (elms[1]) in sensor_names:
			sensor_names[elms[1]] = str(elms[1])
		meanings=[satid_names[elms[0]],sensor_names[elms[1]],'Channel'+str(elms[2])]
	elif vclass=='to3':
		names=['kbufrid','ksensor','klayer','kvarno','kprod_type']
		elms=[int(elm) for elm in key.split(' ') if elm<>'']
		if not (elms[0]) in satid_names:
			satid_names[elms[0]] = str(elms[0])
		if not (elms[1]) in sensor_names:
			sensor_names[elms[1]] = str(elms[1])
		print "elms",elms[0],elms[1],elms[2],elms[3],elms[4]
		meanings=[satid_names[elms[0]],sensor_names[elms[1]],'Layer'+str(elms[2]),varno_names[elms[3]],'Producttype'+str(elms[4])]
	elif vclass=='tcwv':
		names=['kbufrid','ksensor']
		elms=[int(elm) for elm in key.split(' ') if elm<>'']
		if not (elms[0]) in satid_names:
			satid_names[elms[0]] = str(elms[0])
		if not (elms[1]) in sensor_names:
			sensor_names[elms[1]] = str(elms[1])
		meanings=[satid_names[elms[0]],sensor_names[elms[1]]]
	elif vclass=='airep':
		#READ(cdkey,'(a8,x,i10)') cdstatid, ksensor
		names=['cdstatid','ksensor']
		elms=[key[:8],int(key[9:19])]
		meanings=[key[:8].lstrip().rstrip(),'SensorNo'+str(elms[1])]
	elif vclass=='gbrad':
		names=['kbufrid']
		elms=[int(key[:10])]
		meanings=['GBRAD'+str(elms[0])]
	elif vclass=='sfcobs':
		#READ(cdkey,'(a8,i3,i3,i1,a1)') cdstatid, ksubtype, kvarno, kppcode, clchar1
		names=['cdstatid','ksubtype','kvarno','kppcode','clchar1']
		elms=[key[:8],int(key[8:11]),int(key[11:14]),int(key[14:15]),key[15:16]]
		meanings=[key[:8].lstrip().rstrip(),SYNOPDRIBU_subtype_names[elms[1]],varno_names[elms[2]],'ppcode'+str(elms[3]),{'F':'Fixed','M':'Moving'}[elms[4]]]
		if elms[-1]=='F':
			#READ(cdkey,'(16x,i3,i4)') klat, klon
			names.append(['klat','klon'])
			elms.append(int(key[16:19]))
			elms.append(int(key[19:23]))
			meanings.append('Lat'+str(elms[5]))
			meanings.append('Lon'+str(elms[6]))
	else:
		raise ValueError('ERROR unknown VARBC class'+vclass)
	return [names,meanings]
# end of decode_group_key
################################################

################################################
# This function returns the group1 and group2
# names, given the contents of the key
# All the key elements not used in group1
# are put inside group2.
def get_group1_and_group2(vclass,names,meanings):
	n=len(names)
	if 'kbufrid' in names:
		ipos=[names.index('kbufrid')]
	elif 'kvarno' in names:
		ipos=[names.index('kvarno')]
		if 'ksubtype' in names:
			ipos.append(names.index('ksubtype'))
	else:
		ipos=[]
	if ipos<>[]:
		group1=[meanings[ipos1] for ipos1 in ipos]
		group2=[meanings[ipos2] for ipos2 in range(n) if ipos2 not in ipos]
	else:
		group1=[vclass]
		group2=copy.copy(meanings)
	[group1_str,group2_str]=['_'.join(group1),'_'.join(group2)]
	while ' ' in group1_str:
		group1_str=group1_str.replace(' ','')
	while ' ' in group2_str:
		group2_str=group2_str.replace(' ','')
	return [group1_str,group2_str]
# end of get_group1_and_group2
################################################

################################################
# Return multiplication factor for plotting
def get_multiplication_factor(vclass1):
	if vclass1 in 'to3':
		fac=46696
	else:
		fac=1
	return fac
# end of get_multiplication_factor
################################################

############################################
# main part of script

# Get input arguments
[expver,directory]=get_args()

# Form the file mask
maskpart1='varbc'+expver
maskyyyymmddhh=''.join(['[0-9]' for i in range(10)])
mask=maskpart1+maskyyyymmddhh

# Get list of files inside directory, matching the file mask
listfiles=get_files(directory,mask)

# For each file
megastruct={}
for file1 in sorted(listfiles):
	# Extract date, time from file name
	yyyymmdd=file1[len(maskpart1):][:8]
	hhmmss=file1[len(maskpart1)+8:]+'0000'
	# Read file, verifying it matches with expected format, 
	# experiment, date and time
	bigstruct=read_VARBCcycle_file(directory+'/'+file1,yyyymmdd,hhmmss,expver)
# Check to exclude airep data (problems of memory)
	nix=1
	newbigstruct={}
	kays=bigstruct.keys()
	for varbc_ix in kays:
		if bigstruct[varbc_ix]['vclass'] != "airep" :
			newbigstruct[nix]=bigstruct[varbc_ix]
			nix+=1
			bigstruct[varbc_ix]={}
	megastruct[yyyymmdd+hhmmss[:2]]=copy.copy(newbigstruct)

# Construct list of VARBC classes, Sort into Group1 and Group2 levels
cycles=sorted(megastruct.keys()); vclasses=[]; vgroup1s=[]; vgroup2s={}; outstruct={}
for cycle in cycles:
	print "processing",cycle
	kays=megastruct[cycle].keys()
	for varbc_ix in kays:
		vclass1=megastruct[cycle][varbc_ix]['vclass']
		key1=megastruct[cycle][varbc_ix]['key']
		if vclass1 not in vclasses:
			vclasses.append(vclass1)
		[names1,meanings1]=decode_group_key(vclass1,key1)
		[group11,group21]=get_group1_and_group2(vclass1,names1,meanings1)
		fac=get_multiplication_factor(vclass1)
		if group11 not in vgroup1s:
			vgroup1s.append(group11)
			vgroup2s[group11]=[]
			outstruct[group11]={}
		if group21 not in vgroup2s[group11]:
			vgroup2s[group11].append(group21)
			outstruct[group11][group21]={}
		outstruct[group11][group21][cycle]=copy.deepcopy(megastruct[cycle][varbc_ix])
		outstruct[group11][group21][cycle]['varbc_ix']=varbc_ix
		outstruct[group11][group21][cycle]['fac']=fac
		megastruct[cycle].__delitem__(varbc_ix)

# Loop over Group1
for vgroup1 in sorted(vgroup1s):
	destdir=directory+'/'+vgroup1
	if not os.path.exists(destdir):
		os.mkdir(destdir)
	# Loop over Group2
	for vgroup2 in sorted(vgroup2s[vgroup1]):
		if vgroup2.find("/") != -1:
			continue
		fic_output=destdir+'/varbc_'+expver+'_'+vgroup1+'_'+vgroup2
		print "writing file",fic_output
        # THe files will not be removed but appended
		#if os.path.exists(fic_output):
		#	os.remove(fic_output)
		linesout=[]
		for cycle in sorted(outstruct[vgroup1][vgroup2].keys()):
			bigstruct=outstruct[vgroup1][vgroup2][cycle]
			output_string=''
			output_string+=cycle
			output_string+=' '+str(bigstruct['varbc_ix'])
			output_string+=' '+str(bigstruct['fac'])
			output_string+=' '+str(bigstruct['ndata'])
			npredmax=max(bigstruct['predcs'])
			jpred=0
			for ipred in range(npredmax+1):
				if ipred in bigstruct['predcs']:
					result=('%10.3E') % bigstruct['param0'][jpred]
					# Replace missing values by "999". Don't ask.
					if result=="-2.147E+09":
						result='     999  '
					jpred+=1
				else:
					result='      999  '
				output_string+=' '+result
			linesout.append(output_string)
		if linesout<>[]:
			fileout=open(fic_output,mode='a')
			for lineout1 in linesout:
				fileout.write(lineout1+'\n')
			fileout.close()
