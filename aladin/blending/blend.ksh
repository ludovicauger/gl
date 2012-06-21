        #! /usr/bin/ksh
    	# @$-s /bin/ksh
    	# @$-eo -r DFIblending
        # @$-lt 19990 -lT 20000 -lM 1700Mb
    	# @$-lP 4
    	# @$-lV 0mb
    	
        #/////////////////////////////////////////////////////
    	
    	#////////////////DECLARATION////////////
    	
    	#/////////////////////////////////////////////////////


         BLEND_HOME=$workdir/dfi_blending_al15
         BLEND_EXEC=$workdir/dfi_blending_al15
         BLEND_NAM=$HOME/dfi_blending_al15
 
         NAM_001=nam001
    	 NAM_927=nam927
    	
         CLIM_AR=clim_ar
    	 CLIM_AL=climala.HIGH
	 CLIM_AL_LOW=climala.LOW
         CLIM_AL_BLEND=clim_bld
    	 
    	 MYOWNBIN=
    	 GOUROUBIN='al15_op2.01.L9912.x.exe'
    	
         CYCLE_ALD='AL15'
    	 CFPDOM='FRAN'
    	 EXPR_NAME='TESTAL15'
    	 
    	 ASSTART='1999110200'
    	  ASSTOP='1999110300'
		 
         TSTP_HIGH=469.566
    	 TSTP_LOW=1350.
		 
		 TAUS_HIGH=10800.
		 TAUS_LOW=18000.
		 
		 NSTDFI_HIGH=8
		 NSTDFI_LOW=5
    	 
    	 DECDATE="/usr/local/bin/decdate"

        #//  First group of directories //#

        if [ ! -d $BLEND_HOME ]  ; then mkdir -p $BLEND_HOME ; fi
        if [ ! -d ${BLEND_HOME}/TEST ]  ; then mkdir -p ${BLEND_HOME}/TEST ; fi
        if [ ! -d ${BLEND_HOME}/TEMP ]  ; then mkdir -p ${BLEND_HOME}/TEMP ; fi
        if [ ! -d ${BLEND_HOME}/NAM ]  ; then mkdir -p ${BLEND_HOME}/NAM ; fi
    	 
    	#///////////////////////////////////////////////////////
       	
    	#////////////////SUBROUTINES///////////////
    	
    	#///////////////////////////////////////////////////////
    	
    	export VPP_MBX_SIZE=128000000
		
    	#/// Spring cleaning ///
    	
    	# clean_file i1file i2file i3file i4file
    	
        # $1=i1file
    	# $2=i2file
    	# $3=i3file
    	# $4=i4file
   	
    	clean_files () {
    	
	mkdir tt$$

    	for i in $* ; do
      	
    		mv $i 		tt$$/$i
    		
    	done
    	
    	rm *

		
    	for i in $* ; do
    	
    		cp tt$$/$i  $i
    				
    	done
    	
    	rm -r tt**
    	
      }
    	
    	#///////////////E927 Configuration//////////////////////
   	
    	# e927 I_E927 O_E927 info_func TYPE
    	# $1 = I_E927
    	# $2 = O_E927
        # $3 = info_func
        # $4 = TYPE (AR_AL,AL_LOW,LOW_AL,AR_AL_LOW)
        # $5 = LFPMOIS (F/T)
      
	#//////////////////////////////////////////////////////
       	
       	
       	e927 () {
       	
       set -x 

        cd    $BLEND_HOME/TEST
       	       	   	
      	#///cleaning of old files///
      	
      	rm -f ifs* lola core* fort* 
      	
      	export VPP_MBX_SIZE=128000000    
      	
      	if [ $4 = 'AR_AL_LOW' ]
      	then
      	    
      		 e927 $1 ICMSH_IN_INIT 'interAR2AL'  'AR_AL'   'F' 
      		 
      	    clean_files ICMSH_IN_INIT
      	    
      		 e927 ICMSH_IN_INIT $2 'interAL2LOW' 'AL_LOW'  'F'  
      		 
      	else
      	  
      	  if [ $4 = 'AL_LOW' ]
      	  then 
      	  
      	    MODEL=aladin
      	  
      	    cp ${WRK_NAM}/${NAM_927}_LOW fort.4
      		 
      	    # FINE SCALE CLIMAT: 	INPUT geometry  
      	   
      		 if [ ! -f ${WRK_CLIM}/${CLIM_AL}_${msuiv} ] 
      		 then 
      		 
      		 	ftget ${CLIM_ARC_AL}/M${msuiv}	 ${WRK_CLIM}/${CLIM_AL}_${msuiv} 
      			
      		 fi
      		 
      	    cp  ${WRK_CLIM}/${CLIM_AL}_${msuiv} Const.Clim
      		
      		 # LARGE SCALE CLIMAT:	TARGET geometry  
      	   
      		 if [ ! -f ${WRK_CLIM}/${CLIM_AL_LOW}_${msuiv} ] 
      		 
		 then 
      		 
      	       	 ftget ${CLIM_ARC_AL_LOW}/${CLIM_AL_LOW}_${msuiv}	 ${WRK_CLIM}/${CLIM_AL_LOW}_${msuiv} 
      			
      		 fi    		 
      	    
		 cp  ${WRK_CLIM}/${CLIM_AL_LOW}_${msuiv} const.clim.$CFPDOM
      	
      		 
      	  fi
      	  
      	  
      	  
      	  if [ $4 = 'LOW_AL' ]
      	  then 
      	  
      	    MODEL=aladin
      	  
      	    cp ${WRK_NAM}/${NAM_927}_HIGH fort.4
      		
      		 # LARGE SCALE CLIMAT:	INPUT geometry 
      		 
      		 if [ ! -f ${WRK_CLIM}/${CLIM_AL_LOW}_${msuiv} ] 
      		 
				 then 
      		 
      		 	ftget ${CLIM_ARC_AL_LOW}/${CLIM_AL_LOW}_${msuiv}	 ${WRK_CLIM}/${CLIM_AL_LOW}_${msuiv} 
      			
      		 fi  
				   		 
      	    cp  ${WRK_CLIM}/${CLIM_AL_LOW}_${msuiv} Const.Clim
      		 
      		 
      	    # FINE SCALE CLIMAT: 	TARGET geometry 
      	   
      		 if [ ! -f ${WRK_CLIM}/${CLIM_AL}_${msuiv} ] 
      		 then 
      		 
      		 	ftget ${CLIM_ARC_AL}/M${msuiv}	 ${WRK_CLIM}/${CLIM_AL}_${msuiv} 
      			
      		 fi
      		 
      	    cp  ${WRK_CLIM}/${CLIM_AL}_${msuiv} const.clim.$CFPDOM
      		
      	    
      	  fi
      	  
      	  if [ $4 = 'AR_AL' ]
      	  then 
      	  
      	    MODEL=arpifs 
      	  
      	    cp  ${WRK_NAM}/${NAM_927}_HIGH fort.4
      	
      	    # LARGE SCALE CLIMAT:	INPUT geometry  
      	
      	    if [ ! -f ${WRK_CLIM}/${CLIM_AR}_${msuiv} ] 
      		 then 
      		 
      		 	ftget ${CLIM_ARC_AR}/M${msuiv}	 ${WRK_CLIM}/${CLIM_AR}_${msuiv} 
      			
      		 fi
      		 
      	    cp  ${WRK_CLIM}/${CLIM_AR}_${msuiv} Const.Clim
      		 
      	    # FINE SCALE CLIMAT: 	TARGET geometry 
      	    
      		 if [ ! -f ${WRK_CLIM}/${CLIM_AL}_${msuiv} ] 
      		 then 
      		 
      		 	ftget ${CLIM_ARC_AL}/M${msuiv}	 ${WRK_CLIM}/${CLIM_AL}_${msuiv} 
      			
      		 fi
      		 
      	    cp  ${WRK_CLIM}/${CLIM_AL}_${msuiv} const.clim.$CFPDOM
      	
      	  fi
      	
      	  #///Configuration ALDEXE///
      	  
      	  NCONF=001
      	  VERSION=meteo
      	  CNMEXP='E927'
      	  TSTEP=1800.
      	  NSTOP=t0
      	  ADVEC=eul
      	  CYCLE='AL12'
      	  NBPROC='4'
      	  
      	  #///options d'optimisation a l'execution///
      	
      		export ZOPT="-Wl,-d100,-g250,-e1"
      	  
      	  cp $1 ICMSH${CNMEXP}INIT
      	  
      	  #///run ALADEXE conf e927///
      	  
#------------------------------
if [ "$5" = "T" ]; then
sed s/"LFPMOIS=.F."/"LFPMOIS=.T."/g fort.4 > namprovi
mv namprovi  fort.4
fi
#------------------------------
      	  
      	  
      	  ${WRK_EXE}/ALDEXE -v$VERSION -e$CNMEXP -c$NCONF -t$TSTEP -f$NSTOP -a$ADVEC -m$MODEL $ZOPT  > lola
      	  
      	  status=$?
      	  
      	  rm fort.4
      	  cp lola lola.e927.$4.$3  
      	  
      	  if [ $status -eq 0 ]
      	  then
      	     cp PF${CNMEXP}${CFPDOM}+0000 $2 
      	  else
      	     echo e927 failed $status input $1 $4 $5
      	     exit 300    
      	  fi
      	fi
					
      	}
      	
      	
      	#////////////////E001 Configuration///////////////////////////////////
      	
      	# e001 NSTOP ARCHDIR RS info_func CNMEXP cYYYYMMDD HIGH_LOW TSTEP
      	# $1 = NSTOP
      	# $2 = ARCHDIR
      	# $3 = RS
      	# $4 = DFI or NO_DFI
      	# $5 = CNMEXP
      	# $6 = cYYYYMMDD
      	# $7 = HIGH or LOW
      	# $8 = TSTEP 
      	
      	#/////////////////////////////////////////////////////////////////////
      	
      	e001 () {
      	
      	cd $BLEND_HOME/TEST
      	      	     	
      	export VPP_MBX_SIZE=128000000
      	
      	# cleaning of old files
      	rm -f ifs* lola core* fort* 
      	
      	
      	#//// set initial model time to the namelist NAMRIP //// 
      	#///substitute current date and time to the namelist/// 
      	
      	cYYYYMMDD=$6
      	      	
      	#///Configuration ALDEXE///
      	
      		NCONF=001
      		VERSION=meteo
      		CNMEXP=$5
      		ADVEC=sli
      		TSTEP=$8
      		NSTOP=$1
      		NEINI='2'
      		CYCLE='AL12'
      		NBPROC='4'
      		
      	# namelists
			
			cat ${WRK_NAM}/${NAM_001} | gnam "
			
				&NAMPAR0
				 NPROC=$NBPROC,
                                 NPRTRW=$NBPROC,
                                 NPRGPNS=$NBPROC,
				/
				&NAMPAR1
				 NSTRIN=$NBPROC,
				 NSTROUT=$NBPROC,
				/
			" > ${WRK_NAM}/nam 
			
			
			if [ $4 = 'NO_DFI' ] ; then
			
			   cat ${WRK_NAM}/nam | gnam "
				
				&NAMINI
				 NEINI=0,
				/
				" > ${WRK_NAM}/nam_$4
				
			else
			
				mv ${WRK_NAM}/nam ${WRK_NAM}/nam_$4
			
			fi 
			
			
			if [ $7 = 'HIGH' ] ; then
			
			   cat ${WRK_NAM}/nam_$4 | gnam "
				
				&NAMDFI,
				 LADIFH=.TRUE.,
				 NEDFI=7,
				 NSTDFI=$NSTDFI_HIGH,
				 NTPDFI=4,
				 RTDFI=$TSTP_HIGH,
				 RTDFIA=$TSTP_HIGH,
				 TAUS=$TAUS_HIGH,
				/
				" > ${WRK_NAM}/nam_$4_$7
				
			else 
			
				cat ${WRK_NAM}/nam_$4 | gnam "
				
				&NAMDFI,
				 LADIFH=.TRUE.,
				 NEDFI=7,
				 NSTDFI=$NSTDFI_LOW,
				 NTPDFI=4,
				 RTDFI=$TSTP_LOW,
				 RTDFIA=$TSTP_LOW,
				 TAUS=$TAUS_LOW,
				/
				" > ${WRK_NAM}/nam_$4_$7
				
				NSTOP=t0
			
			fi
								
										 	
      	cp ${WRK_NAM}/nam_$4_$7 fort.4
						
      	#///options d'optimisation a l'execution///
      	
      		export ZOPT="-Wl,-d100,-g250,-e1"
      

      	#////////////////Run of the forecast////////////////////
      	
      	${WRK_EXE}/ALDEXE -v$VERSION -e$CNMEXP -c$NCONF -t$TSTEP -f$NSTOP -a$ADVEC -maladin $ZOPT > lola
      	
        status=$? 

        print 'status=' $?

      	cp lola lola.$4.$7
      	
      	#/////////////////////End of the forecast//////////////////////////////////
      	
      	if [ $status != 0 ]
      	then
      	  echo e001 failed $status $4 mode $7
      	  exit 400    
      	fi
      	
      	
      	#///Storage of the historic files///
      	#/////////Backup to the disk////////
      	
      	for f in ICMSH${CNMEXP}+????
      	
      	do
      	  
      	  OUTPUT_PATH=$2/ICMSH${CNMEXP}+$(echo $f | cut -c 11-).$3
      	  cp $f $OUTPUT_PATH
      	
      	done
      	
      	rm -f ICMSH${CNMEXP}INIT ELSCF${CNMEXP}ALBC*
      	rm -f fort.4
      	
      	}
      	
      	
      	#////////////////Date, Date +1 NT, Date -1 NT/////////////
      	
      	calcdate () {
      	
      	 YYYYMMDDHH=$1
      	 
      	 NT=`echo 			$YYYYMMDDHH | cut -c9-10` 
      	 DD=`echo 			$YYYYMMDDHH | cut -c7-8`
      	 MM=`echo 			$YYYYMMDDHH | cut -c5-6`
      	 YYYY=`echo 		$YYYYMMDDHH | cut -c-4`
      	 YYYYMMDD=`echo 	$YYYYMMDDHH | cut -c-8`
      	
      	
      	     typeset -2Z ppNT=`expr $NT + 6`     # right justify  filled with zero
      	      
      			if [ $ppNT = 24 ]
      			then ppNT=00
      				
      	               pYYYYMMDD=` $DECDATE $YYYYMMDD +1 `  
      	               pDD=`echo 				$pYYYYMMDD | cut -c7-8` 
      	               pMM=`echo 				$pYYYYMMDD | cut -c5-6`
      	               pYYYY=`echo 			$pYYYYMMDD | cut -c-4`
      	       
      	         else
      	               pDD=$DD
      	               pMM=$MM
      	               pYYYY=$YYYY
      	        fi
      	
      	     typeset -2Z mmNT=`expr $NT - 6`     # right justify  filled with zero
      	      
      			if [ $mmNT = -6 ]
      	      then mmNT=18
      	      
      			         mYYYYMMDD=`$DECDATE $YYYYMMDD -1 `  
      	               mDD=`echo $mYYYYMMDD   | cut -c7-8` 
      	               mMM=`echo $mYYYYMMDD   | cut -c5-6`
      	               mYYYY=`echo $mYYYYMMDD | cut -c-4`
      	      
      			   else
      	      
      			         mDD=$DD
      	               mMM=$MM
      	               mYYYY=$YYYY
      	               mYYYYMMDD=$YYYYMMDD
      						
      	        fi
      			  
      	# typeset define just local variables
      	 
      	 pNT=$ppNT
      	 mNT=$mmNT
      	 
      	}
      	
#=========================================================================
#
# sumfiela
#
# WARNING:a) names of all files should be character*14
#         b) before any action first copy FIRST file in REZ file to save spec data 
#            as result spectar data and rest of surface data
#         c) after first step SAVE REZ data, and than for the second step do b) once again
#
#------------------------------------------------------------------------------
##          + anal(ARPE)    - gues(ARPE)    + gues(ALAD)   spe gues(ALAD)  resu ICMSHALASINITA
##sumfiela ICMSHARPR+eeAR  ICMSHARPR+6eAR  ICMSHALAS+S006  ICMSHALAS+S006  ICMSH${CCNEXP}INITA

 sumfiela () {

 set -x
 
 ANA_AR=$1
 GUE_AR=$2
 GUE_AL=$3
 SPG_AL=$4
 
#  first substraction ANA_AR  -  GUE_AR
    	
cat >${WRK_NAM}/blendsur.namel <<KONEC
 &NAMBLENDSUR
 fname1='${ANA_AR}'
 fname2='${GUE_AR}'
 fname3='BlendREZA+a000'
 zsigns=-1.
 zsignl=-1.
 &END
KONEC

   cp ${WRK_NAM}/blendsur.namel ${WRK_NAM}/blendsuraI.namel 
   cp ${WRK_NAM}/blendsur.namel fort.4
   cp $ANA_AR BlendREZA+a000
   ${WRK_EXE}/blendsur.exe 

status=$?
if [ $status -ne 0 ]
then
echo sumfiela failed, EXIT 
exit 300
fi

 
#  second  sum GUE_AL  +  (ANA_AR  -  GUE_AR)
 
   cp BlendREZA+a000 BlendINTE+a000
   cp $SPG_AL BlendREZA+a000
 
cat >${WRK_NAM}/blendsur.namel <<KONEC
 &NAMBLENDSUR
 fname1='${GUE_AL}'
 fname2='BlendINTE+a000'
 fname3='BlendREZA+a000'
 zsigns=1.
 zsignl=1.
 &END
KONEC
   cp ${WRK_NAM}/blendsur.namel ${WRK_NAM}/blendsuraII.namel 
   cp ${WRK_NAM}/blendsur.namel fort.4
   ${WRK_EXE}/blendsur.exe

status=$?
if [ $status -ne 0 ]
then
echo sumfiela failed, EXIT  
exit 300
fi


   
   cp BlendREZA+a000 $5
}
      	 
 
      	#=========================================================================
      	#
      	# sumfielb
      	#
      	# WARNING:a) names of all files should be character*14
      	#         b) before any action first copy FIRST file in REZ file to save spec data 
      	#            as result spectral data and rest of surface data 
      	#         c) after first step SAVE REZ data, and than for the second step do b) once again
      	#
      	#------------------------------------------------------------------------------
      	##       +ICMSHALASINITA-.05ICMSHALASINITA+.05anal(ARPE) spe gues(ALAD) resu ICMSHALASINITB
      	##sumfielb ICMSHALASINITA ICMSHALASINITAA  ICMSHARPR+eeAR ICMSHALAS+S006 ICMSH${CCNEXP}INITB
      	
      	sumfielb () {
      	 
      	 set -x
      	 
      	BLM_AA=$1
      	BLP_AA=$2
      	ANA_AR=$3
      	SPG_AL=$4
      	 
      	#  first   BLM_AA - 0.05 BLP_AA
      	 
      	cat >${WRK_NAM}/blendsur.namel <<KONEC
      	 &NAMBLENDSUR
      	 fname1='${BLM_AA}'
      	 fname2='${BLP_AA}'
      	 fname3='BlendREZA+b000'
      	 zsignl=-0.05
      	 zsigns=-1.
      	 &END
KONEC
      	
      	   cp ${WRK_NAM}/blendsur.namel ${WRK_NAM}/blendsurbI.namel 
      	   cp ${WRK_NAM}/blendsur.namel fort.4
      	   cp $BLM_AA BlendREZA+b000
      	 
      	   ${WRK_EXE}/blendsur.exe 

status=$?
if [ $status -ne 0 ]
then
echo sumfielb failed, EXIT 
exit 300
fi


      	 
      	#  second  sum 0.95 BLM_AA + 0.05 ANA_AR 
      	 
      	   cp BlendREZA+b000 BlendINTE+b000
      	   cp $SPG_AL BlendREZA+b000
      	 
      	cat >${WRK_NAM}/blendsur.namel <<KONEC
      	 &NAMBLENDSUR
      	 fname1='BlendINTE+b000'
      	 fname2='${ANA_AR}'
      	 fname3='BlendREZA+b000'
      	 zsignl=0.05
      	 zsigns=1.
      	 &END
KONEC
      	   cp ${WRK_NAM}/blendsur.namel ${WRK_NAM}/blendsurbII.namel 
      	   cp ${WRK_NAM}/blendsur.namel fort.4
      	
      	   ${WRK_EXE}/blendsur.exe

status=$?
if [ $status -ne 0 ]
then
echo sumfielb failed, EXIT 
exit 300
fi

 
      	   
      	   cp BlendREZA+b000 $5
      	}      	 
      	#=========================================================================
      	#
      	# sumfield
      	#
      	# WARNING:a) names of all files should be character*14
      	#         b) before any action first copy FIRST file in REZ file to save spec data 
      	#            as result spectar data and rest of surface data
      	#         c) after first step SAVE REZ data, and than for the second step do b) once again
      	#
      	#------------------------------------------------------------------------------
      	###                      DFI(ARPE)      DFI(ALAD)        ALAD06          resultat (first)
      	###         sumfield  ICMSHARPI+0000 ICMSHALAI+0000  ICMSHALAS+0006     ICMSH${CCNEXP}INIT
      	
      	sumfield () {
      	
      	set -x
      	
      	DFI_AR=$1
      	DFI_AL=$2
      	ALAD06=$3
      	CH_BLE=$4
      	
      	#  first substraction
      	
      		cat >${WRK_NAM}/blend.namel <<KONEC
      	 		&NAMBLEND
      	 		fname1='${DFI_AR}'
      	 		fname2='${DFI_AL}'
      	 		fname3='BlendREZA+0000'
      	 		nsign=-1
      	 		&END
KONEC
				      	
      	   cp ${WRK_NAM}/blend.namel ${WRK_NAM}/blendspecI.namel 
      	   cp ${WRK_NAM}/blend.namel fort.4
      	   cp $DFI_AR BlendREZA+0000
      	
      	   ${WRK_EXE}/blend.exe
      	    
status=$?
if [ $status -ne 0 ]
then
echo sumfield failed, EXIT 
exit 300
fi
      	
      	#  second  sum
      	
      	   cp BlendREZA+0000 BlendINTE+0000
      	   cp $CH_BLE BlendREZA+0000
      	
      		cat >${WRK_NAM}/blend.namel <<KONEC
      	 		&NAMBLEND
      	 		fname1='${ALAD06}'
      			fname2='BlendINTE+0000'
      	 		fname3='BlendREZA+0000'
      	 		nsign=1
      	 		&END
KONEC
      	   cp ${WRK_NAM}/blend.namel ${WRK_NAM}/blendspecII.namel
      	   cp ${WRK_NAM}/blend.namel fort.4
      	   
      	   ${WRK_EXE}/blend.exe
      	    
status=$?
if [ $status -ne 0 ] 
then           
echo sumfield failed, EXIT             
exit 300       
fi          	 
      	   cp BlendREZA+0000 $5
      	}

      	
      	#=========================================================================
      	#
      	# Check_limits
      	#
      	# WARNING:a) names of all files should be character*14
      	#            before start copy ICMSHALASINITB to ICMSHALASINITC
      	#------------------------------------------------------------------------------
      	###      check_limits  ICMSHALASINITB  ICMSHALASINITC
      	check_limits () {
      	
      	set -x
      	
      	BLE_IN=$1
      	CHB_OU=$2
      	
      	cat >${WRK_NAM}/check_limits.namel <<KONEC
      	 &NAMCHECK_LIMITS
      	 fname1='${BLE_IN}'
      	 fname3='${CHB_OU}'
      	 &END
KONEC
      	 
      	   cp ${WRK_NAM}/check_limits.namel fort.4
      	 
      	   ${WRK_EXE}/check_limits.exe 

status=$?
if [ $status -ne 0 ]
then     
echo Check_limits failed, EXIT 
exit 300 
fi  
      	 
      	}
      	
      	
      	
      	
      	#//////////////////////////////////////////
      	
      	#/////////////////// START ////////////////
      	
      	#//////////////////////////////////////////
      	
      	banner blending
      	
        set -x

      	cd $BLEND_HOME/TEST
   			
      	#///call sub : initialisation des dates, heures reseaux ...///
      	
      	DATE=$ASSTART
			
			while [ $DATE != $ASSTOP ]
			
			do
			
			calcdate $DATE      	 
      	
      	#/// Definitions des variables arpege (paths d'archive) ///
      	 
      	 AR_ASSIM_DIR="~mxpt001/arpege/oper/assim" 		                                          # input arpege archive
      	 cAR_ASSIM_DIR=${AR_ASSIM_DIR}/$YYYY/$MM/$DD/r$(echo $NT | sed -e 's/0//')                # assim 0
      	 mAR_ASSIM_DIR=${AR_ASSIM_DIR}/$mYYYY/$mMM/$mDD/r$(echo $mNT | sed -e 's/0//')            # assim - 1  
      	 
      	 CLIM_ARC_AR="/divmet/marp/marp001/public/vpp/clim_mod_arp/AI"              # clim arp path
      	 CLIM_ARC_AL="/divmet/marp/marp001/public/vpp/clim_mod_ald/AC"              # clim ald path
      	 CLIM_ARC_AL_LOW="/home/m/mrpe/mrpe692/BLENDING-KARIM/RESULT/CLIM"			 # clim low resolution ald path
			  
      	#/// Definitions des variables aladin (paths domaine de travail : HOME de kami) ///
      	 
      	 WRK_DIR=$BLEND_HOME/TEMP                                        # local tempo
      	 WRK_CLIM=${WRK_DIR}/CLIM                                       # local clim
# local nam 
         WRK_NAM=${BLEND_NAM}/TEMP/NAM
# ALDEXE,blend,blendsur,check_limits
         WRK_EXE=${BLEND_EXEC}/TEMP/EXEC
      	 
      	 cAL_BL_WRK_DIR=$WRK_DIR/$YYYYMMDD/${EXPR_NAME}/ASSIM           # output local
      	 mAL_BL_WRK_DIR=$WRK_DIR/$mYYYYMMDD/${EXPR_NAME}/ASSIM          # input local
      	
      	#/// Setting of the Aladin's paths ///
      	 
      	 ARC_DIR=ARCHIV                     	                         # archive perso
      	 ARC_CLIM=${ARC_DIR}/CLIM                                       # archive clim 
      	 ARC_NAMLIST=${ARC_DIR}/NAM_${CYCLE_ALD}                        # archive nam
         ARC_EXEC=${ARC_DIR}/EXEC_${CYCLE_ALD}                          # archive executables
      	 
      	 cAL_BL_ARC_DIR=${ARC_DIR}/${YYYYMMDD}/${EXPR_NAME}/ASSIM       # output  archive
      	 mAL_BL_ARC_DIR=${ARC_DIR}/${mYYYYMMDD}/${EXPR_NAME}/ASSIM      # input   archive
      	 
      	#/// Creation of the directories ///
      	
      		ftuas << EOF 
      		mkdir $ARC_DIR
      		mkdir ${ARC_DIR}/${mYYYYMMDD}
      		mkdir ${ARC_DIR}/${mYYYYMMDD}/${EXPR_NAME}
      	        mkdir ${ARC_DIR}/${mYYYYMMDD}/${EXPR_NAME}/ASSIM	
                mkdir $mAL_BL_ARC_DIR
      		mkdir ${ARC_DIR}/${YYYYMMDD}
      		mkdir ${ARC_DIR}/${YYYYMMDD}/${EXPR_NAME}
                mkdir $cAL_BL_ARC_DIR
EOF
      		
      	#/// Working directories in Kami ///

        if [ ! -d $WRK_DIR ]  ; then mkdir -p $WRK_DIR ; fi
     	
      	if [ ! -d $mAL_BL_WRK_DIR ]  ; then mkdir -p $mAL_BL_WRK_DIR ; fi
      	if [ ! -d $cAL_BL_WRK_DIR ]  ; then mkdir -p $cAL_BL_WRK_DIR ; fi    
         if [ ! -d $mAL_BL_ARC_DIR ]  ; then mkdir -p $mAL_BL_ARC_DIR ; fi
         if [ ! -d $cAL_BL_ARC_DIR ]  ; then mkdir -p $cAL_BL_ARC_DIR ; fi	
      	

         if [ ! -d $WRK_CLIM         ]  ; then mkdir -p $WRK_CLIM       ; fi
      	if [ ! -d $WRK_NAM          ]  ; then mkdir -p $WRK_NAM        ; fi
       	if [ ! -d $WRK_EXE          ]  ; then mkdir -p $WRK_EXE        ; fi
      							
      	if [ `ls $WRK_NAM | wc -l` -eq 0 ]
      	then
      	 
      	          ftget ${ARC_NAMLIST}/${NAM_927}_LOW     ${WRK_NAM}/${NAM_927}_LOW
      	          ftget ${ARC_NAMLIST}/${NAM_927}_HIGH    ${WRK_NAM}/${NAM_927}_HIGH
      	          ftget ${ARC_NAMLIST}/${NAM_001}         ${WRK_NAM}/${NAM_001}
      	
      	fi

        if [ ! -f ${WRK_EXE}/blend.exe ]
        then
                  ftget ${ARC_EXEC}/blend.exe ${WRK_EXE}/blend.exe
        fi

        if [ ! -f ${WRK_EXE}/blendsur.exe ]
        then
                  ftget ${ARC_EXEC}/blendsur.exe ${WRK_EXE}/blendsur.exe
        fi

        if [ ! -f ${WRK_EXE}/check_limits.exe ]
        then
                  ftget ${ARC_EXEC}/check_limits.exe ${WRK_EXE}/check_limits.exe
        fi
        chmod +x ${WRK_EXE}/blend.exe
        chmod +x ${WRK_EXE}/blendsur.exe
        chmod +x ${WRK_EXE}/check_limits.exe
      				
        #/////////////////////////////////////////////////////////////////////
      	
      	#/////////////////////////////Execution///////////////////////////////
      	
      	#/////////////////////////////////////////////////////////////////////
      	
			
			#///Acquisition de l'executable///
  
      	if [ x$MYOWNBIN = x ] ; then 
      	
      		gget ${GOUROUBIN}
      		mv   ${GOUROUBIN} ${WRK_EXE}/ALDEXE
      		
      	fi
			     	
      	#/// get data from ARPEGE assimilation in tmpdir kami ///
      	   
      				    ftget ${cAR_ASSIM_DIR}/icmsharpe+0000 icmsharpe+0000.$NT 
      	   			 ftget ${cAR_ASSIM_DIR}/icmsharpe+0006 icmsharpe+0006.$NT 
      		
      					 CCNEXP='ALAS' ; export CCNEXP
							 
      	#///get data from previous ALADIN blending assimilation///
      	
      	   			 ftget ${mAL_BL_ARC_DIR}/ICMSH${CCNEXP}+0006.$mNT ${mAL_BL_WRK_DIR}/ICMSH${CCNEXP}+0006.$mNT
      	
      	   status=$?
      	   
      		if [ $status != 0 ] # if no previous Aladin's assimilation 
      	   then 
      		
      	        ##################
      	        ### COLD START ###
      		##################
      	              
      	#/// !!! Previous Arpege's assimilation!!! ///

                     echo cold start is initiated
      	
      	             msuiv=$mMM
      					 
		     CCNEXP='ALAS' ; export CCNEXP
      	             
		     ftget ${mAR_ASSIM_DIR}/analyse   		icmsharpe+anal.$mNT 
      	             ftget ${mAR_ASSIM_DIR}/icmsharpe+0000 	icmsharpe+0000.$mNT 
      	             ftget ${mAR_ASSIM_DIR}/icmsharpe+0006 	icmsharpe+0006.$mNT

	
      	#/// !!! COUPLAGE !!! ///
      	      	
      	             e927 	icmsharpe+anal.$mNT   ICMSH${CCNEXP}INIT     'first'   'AR_AL' 'F'
      	             e927 	icmsharpe+0000.$mNT   ELSCF${CCNEXP}ALBC000  'second'  'AR_AL' 'F'
      	             e927 	icmsharpe+0006.$mNT   ELSCF${CCNEXP}ALBC001  'third'   'AR_AL' 'T'

      	
      	#/// !!!PREVI ALADIN_6h et SAUVEGARDE sur machine archivage!!! ///
      	
      	             
      	             NSTOP=h6   
      	             TSTEP=$TSTP_HIGH
      					 
      	             e001 $NSTOP $mAL_BL_WRK_DIR $mNT 'DFI' $CCNEXP $mYYYYMMDD 'HIGH' $TSTEP
      	            
      	             ftput   ${mAL_BL_WRK_DIR}/ICMSH${CCNEXP}+0006.$mNT ${mAL_BL_ARC_DIR}/ICMSH${CCNEXP}+0006.$mNT
							 
							 rm * # phase debug
      					 				       
      	     fi
				  
			#############################	  
			### END OF THE COLD START ###
			#############################	  
			

                        echo blending cycle is continued
      	
      	#// !!!Recovery of previous ALADIN's ASSIMILATION on KAMI's HOME --> tmpdir!!! ///
      	
      	      		cp ${mAL_BL_WRK_DIR}/ICMSH${CCNEXP}+0006.$mNT . 
      	
      	#/// !!!start transforming  previous ALADIN BLENDING ASSIMILATION!!! /// # in LOW resolution for DFI_LOW
      	
      	            msuiv=$MM
      					
      	            CCNEXP='ALAR' ; export CCNEXP
      					
      	#/// !!!previous ALADIN'S BLENDING ASSIMILATION in LOW!!! ///
      	            
							ls -lrt # phase debug
							
                    e927  ICMSHALAS+0006.$mNT  ICMSH${CCNEXP}INIT  'LOW'  'AL_LOW' 'F'
                    
      					
      	            cp  ICMSH${CCNEXP}INIT   ELSCF${CCNEXP}ALBC000
      	            cp  ICMSH${CCNEXP}INIT   ELSCF${CCNEXP}ALBC001
      					
      					clean_files ICMSH${CCNEXP}INIT ELSCF${CCNEXP}ALBC000 ELSCF${CCNEXP}ALBC001
      	        
      	#/// !!! DFI_LOW for the ALADIN's coming part !!! /// 
      	
      	            NSTOP=t0  # E001-->JUST DFI 
							  
      	            TSTEP=$TSTP_LOW
      					
							ls -lrt # phase debug
							
      	            e001  $NSTOP 	$cAL_BL_WRK_DIR 	$NT 	'DFI' 	$CCNEXP  $YYYYMMDD 	'LOW' 	$TSTEP
      	            
      					ls -lrt
      					
      					clean_files ICMSH${CCNEXP}+0000 
      	            
													
      	#/// !!!results in HIGH!!! ///
      	
      	           e927 	ICMSH${CCNEXP}+0000  ICMSHALAI+0000 	'ALADIN_DFI_TO_HIGH' 	'LOW_AL'  'F'
      				  
						  ls -lrt # phase debug
						  
      	           ftput   ICMSHALAI+0000 	${cAL_BL_ARC_DIR}/ICMSHALAI+0000
      	           rm *
      	           
      				  pwd
      	           ls -lrt
      				  
      	
      	#/// !!!start transforming ARPEGE ANALYSIS!!! /// # in LOW resolution for  DFI_low
      	
      	            msuiv=$MM
      					
      	            CCNEXP='ARPR' ; export CCNEXP		
      							
      	#/// !!!ARPEGE ASSIMILATION 0h00 "reseau courant" in ALADIN_LOW!!! ///
      	            
      					ftget ${cAR_ASSIM_DIR}/analyse icmsharpe+0000.$NT 
      					
      	            e927  icmsharpe+0000.$NT 	ICMSH${CCNEXP}INIT 	'LOW_ARPEGE' 	'AR_AL_LOW'  'F'  
      	            
      					cp  ICMSH${CCNEXP}INIT  	ELSCF${CCNEXP}ALBC000 
      	            cp  ICMSH${CCNEXP}INIT  	ELSCF${CCNEXP}ALBC001
      	            
      					clean_files ELSCF${CCNEXP}ALBC000 ELSCF${CCNEXP}ALBC001 ICMSH${CCNEXP}INIT
      	
      	            ls -lrt
      	            
      					NSTOP=t0 # E001-->JUST DFI    
							
      	            TSTEP=$TSTP_LOW
      					
      	#/// !!! DFI_LOW for the ARPEGE's coming part !!! ///				
      	
      	            e001  $NSTOP 	$cAL_BL_WRK_DIR 	$NT 	'DFI' 	$CCNEXP  $YYYYMMDD 	'LOW' 	$TSTEP
      	
      					clean_files ICMSH${CCNEXP}+0000
      					
      	#/// !!!results in HIGH!!! ///
      	            
      	            e927  ICMSH${CCNEXP}+0000  ICMSHARPI+0000 	'ARPEGE_DFI_TO_HIGH' 	'LOW_AL'  'F'
      	            
      	            ftput  	ICMSHARPI+0000 	${cAL_BL_ARC_DIR}/ICMSHARPI+0000
      					
      	            rm *
      					
      	#/////////////////////////
      	#/// SURFACE BLENDING ////
      	#/////////////////////////
      	
      	                  					
      	            CCNEXP='ARPR' ; export CCNEXP
      	      		msuiv=$MM
										
				         ftget ${mAL_BL_ARC_DIR}/ICMSHALAS+0006.$mNT			ICMSHALAS+0006.$mNT
      				   ftget ${mAR_ASSIM_DIR}/icmsharpe+0006 			      icmsharpe+0006.$mNT
				         ftget ${cAR_ASSIM_DIR}/icmsharpe+0000 			      icmsharpe+0000.$NT
				         
      					e927 	icmsharpe+0006.$mNT	 ICMSH${CCNEXP}+6eAR.$mNT  'gues_ar'      'AR_AL'  'F'
      					      					
      					e927 	icmsharpe+0000.$NT	 ICMSH${CCNEXP}+eeAR       'low_arpege'   'AR_AL'  'F'
      				      	      	
      		 			CCNEXP='ALAS' ; export CCNEXP
      					      	
      					clean_files ICMSHARPR+6eAR.$mNT ICMSHARPR+eeAR ICMSH${CCNEXP}+0006.$mNT 
      	
      					cp ICMSH${CCNEXP}+0006.$mNT	 ICMSH${CCNEXP}+S006
      					cp ICMSH${CCNEXP}+0006.$mNT 	 ICMSH${CCNEXP}+SA06
					      cp ICMSHARPR+6eAR.$mNT  	    ICMSHARPR+6eAR      				      	
      	
		#/// !!!    + anal(ARPE)   - gues(ARPE)   + gues(ALAD)  spe gues(ALAD)  resu ICMSHALASINITA !!! ///

		sumfiela  ICMSHARPR+eeAR ICMSHARPR+6eAR ICMSH${CCNEXP}+S006  ICMSH${CCNEXP}+SA06  ICMSH${CCNEXP}INITA
		 
   					CCNEXP='ALAS' ; export CCNEXP
   					msuiv=$MM
   	
   					clean_files ICMSH${CCNEXP}INITA ICMSHARPR+eeAR ICMSH${CCNEXP}+0006.$mNT
   	
   					cp ICMSH${CCNEXP}INITA  	   ICMSH${CCNEXP}INIAA
   					cp ICMSH${CCNEXP}+0006.$mNT 	ICMSH${CCNEXP}+S006
   	
   	#/// !!!          0.95  * ICMSHALASINITA        + .05 * anal(ARPE) !!! ///
   	#/// !!!  ( +ICMSHALASINITA-.05ICMSHALASINIAA ) + .05 * anal(ARPE) spe gues(ALAD) resu ICMSHALASINITB !!! ///
   	
   	sumfielb  ICMSH${CCNEXP}INITA ICMSH${CCNEXP}INIAA ICMSHARPR+eeAR ICMSH${CCNEXP}+S006 ICMSH${CCNEXP}INITB
   	
   					clean_files ICMSH${CCNEXP}INITB
   	
   	#/// !!! Check limits of surface fields !!! ///	
   	
   					CCNEXP='ALAS' ; export CCNEXP
   					msuiv=$MM
   	
		cp ICMSH${CCNEXP}INITB ICMSH${CCNEXP}INITC
		
   	check_limits  ICMSH${CCNEXP}INITB  ICMSH${CCNEXP}INITC 
   	
   					clean_files   ICMSH${CCNEXP}INITC
   	
   	        				
   	#/// !!!SAVING results!!! /// 
   	
   					ftput  ./ICMSH${CCNEXP}INITC ${cAL_BL_ARC_DIR}/ICMSH${CCNEXP}INITC
   	
   					CCNEXP='ALAS'
   					
   	#/// SPECTRAL BLENDING ///            
   	
   	            ftget ${cAL_BL_ARC_DIR}/ICMSHARPI+0000               ICMSHARPI+0000
   	            ftget ${cAL_BL_ARC_DIR}/ICMSHALAI+0000               ICMSHALAI+0000
   	            ftget ${mAL_BL_ARC_DIR}/ICMSHALAS+0006.$mNT          ICMSHALAS+0006
   	
   	
   	#/// !!!       	+ DFI(ARP)        - DFI(ALA)     + ALAD06  		 spe ICMSHALASINITC 	res ICMSHALASINIT !!! ///
   	           
   	sumfield        ICMSHARPI+0000 	ICMSHALAI+0000  ICMSHALAS+0006 		ICMSHALASINITC 	ICMSH${CCNEXP}INIT
   					
   	            ftput  ICMSH${CCNEXP}INIT ${cAL_BL_ARC_DIR}/BLEND_${YYYYMMDD}_${NT}
   	
   	#/// !!!get data from ARPEGE's ASSIMILATION in tmpdir kami!!! ///
   	
   	   			ftget ${cAR_ASSIM_DIR}/icmsharpe+0000 icmsharpe+0000.$NT 
   	   			ftget ${cAR_ASSIM_DIR}/icmsharpe+0006 icmsharpe+0006.$NT 
   	
   	#/// !!!ARPEGE ASSIMILATION 6h00 "reseau courant" in ALADIN_HIGH!!! ///  
   	
   	            e927  icmsharpe+0000.$NT 	ELSCF${CCNEXP}ALBC000 	'HIGH_AR'  'AR_AL'  'F' 
   	               
   	            e927  icmsharpe+0006.$NT 	ELSCF${CCNEXP}ALBC001 	'HIGH_AR'  'AR_AL'  'T'    
   	             	
                    clean_files ICMSH${CCNEXP}INIT ELSCF${CCNEXP}ALBC000 ELSCF${CCNEXP}ALBC001  
   	
   	#/// !!!ALADIN'S INTEGRATION 6h00 for ASSIMILATION "reseau courant"!!! ///
   	
   	            NSTOP=h6   
   	            TSTEP=$TSTP_HIGH
   	
   	            e001  $NSTOP 	$cAL_BL_WRK_DIR 	$NT 	'NO_DFI'  $CCNEXP  $YYYYMMDD 	'HIGH' 	$TSTEP
   	
   	#/// !!!SAVING results!!! /// 
   	
   	            ls -lrt
   					
   	            ftput  ${cAL_BL_WRK_DIR}/ICMSH${CCNEXP}+0006.$NT  	${cAL_BL_ARC_DIR}/ICMSH${CCNEXP}+0006.$NT

#------
echo ""
echo "Blending for $DATE completed"
echo ""		
              DATE=$pYYYY$pMM$pDD$pNT
echo ""		
echo "6 h forecast for $DATE ready"		
echo "Next cycle for $DATE will start now .."                
echo ""
#------
		done
#
echo ""
echo "blending assimilation cycle is completed from $ASSTART until $ASSTOP"
echo ""
#
ja 
banner over		
#			
   	exit 0
   	
   	
