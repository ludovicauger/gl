  MODULE DECO_BUFR_GEOS

  USE MOD_RAD_BIAS_1C

  CONTAINS

    FUNCTION UNBUFR_BIAS(rad_start,rad_end,        &
                         bias_start,bias_end,      &
                         dev_start,dev_end,        &
                         an_dev_start,an_dev_end,  &
                         pland,ptskin,pt2m,klen,vals)


    IMPLICIT NONE

    TYPE(BIAS) :: UNBUFR_BIAS

    INTEGER, INTENT(IN) :: rad_start,rad_end,bias_start,bias_end      ,&
                           dev_start,dev_end,an_dev_start,an_dev_end  ,&
                           klen
    INTEGER, INTENT(IN) :: pland,ptskin,pt2m


    REAL, INTENT(IN) :: vals(:)
    integer i

    unbufr_bias%n_header = end_header - start_header + 1
    unbufr_bias%header(1)= vals(1+6)
    unbufr_bias%header(2)= vals(6+6)
    unbufr_bias%header(3)= vals(7+6)
    unbufr_bias%header(4)= vals( 8+6)
    unbufr_bias%header(5)= vals( 9+6)
    unbufr_bias%header(6)= vals(10+6)
    unbufr_bias%header(7)= vals(11+6)
    unbufr_bias%header(8)= vals(12+6)
    unbufr_bias%header(9)= vals(13+6)
    unbufr_bias%header(13)= 10          
    if(NINT(vals(pland)) == 1)unbufr_bias%header(20)= 0   ! land in bcor convention
    if(NINT(vals(pland)) == 0)unbufr_bias%header(20)= 1   ! sea
    unbufr_bias%sat_no = NINT(unbufr_bias%header(1))
    unbufr_bias%header(12)= 32          
    if(unbufr_bias%header(20) == 0)unbufr_bias%header(12)=32
    unbufr_bias%year   = NINT(unbufr_bias%header(2))
    unbufr_bias%month  = NINT(unbufr_bias%header(3))
    unbufr_bias%day    = NINT(unbufr_bias%header(4))
    unbufr_bias%hour   = NINT(unbufr_bias%header(5))
    unbufr_bias%min    = NINT(unbufr_bias%header(6))
    unbufr_bias%sec    = NINT(unbufr_bias%header(7))

    unbufr_bias%lat    = unbufr_bias%header(8)
    unbufr_bias%long   = unbufr_bias%header(9)


    unbufr_bias%proc_flag = NINT(unbufr_bias%header(12))                            
    unbufr_bias%scan_pos  = NINT(unbufr_bias%header(13))
    unbufr_bias%land      = NINT(unbufr_bias%header(20))

!   Add (undo) previous bias correction on radiances and deviations.

    unbufr_bias%n_channels = rad_end - rad_start + 1
    unbufr_bias%brig_temp(1:unbufr_bias%n_channels) = vals(rad_start:rad_end)
    unbufr_bias%deviation(1:unbufr_bias%n_channels) = vals(dev_start:dev_end) &
                                                    + vals(bias_start:bias_end)
    unbufr_bias%an_deviation(1:unbufr_bias%n_channels) = vals(an_dev_start:an_dev_end) &
                                                    + vals(bias_start:bias_end)
    unbufr_bias%bias_corr(1:unbufr_bias%n_channels) = vals(bias_start:bias_end)

    unbufr_bias%n_temp_levels = 3
    unbufr_bias%temp_levels(1:unbufr_bias%n_temp_levels) = 0.
    unbufr_bias%P_surf = 1000.
    unbufr_bias%mod_dry(1:unbufr_bias%n_temp_levels) = 0.
    unbufr_bias%T2m =vals(pt2m)  
    unbufr_bias%T_skin =vals(ptskin) 

    unbufr_bias%n_hum_levels = 3
    unbufr_bias%hum_levels(1:unbufr_bias%n_hum_levels) = 0.
    unbufr_bias%mod_hum(1:unbufr_bias%n_hum_levels) = 0.
    unbufr_bias%Q2m = 0.                   
    unbufr_bias%sensor     = 0
    unbufr_bias%dvar1_error = 0

    RETURN
    END FUNCTION UNBUFR_BIAS

  END MODULE DECO_BUFR_GEOS

!--------------------------------------------------------------------------

  PROGRAM BIASPREP

  USE DECO_BUFR_GEOS

  IMPLICIT NONE

! ACCUMULATE STATS FROM FEEDBACK FILES FOR BIAS CORRECTION PROGS
!--------------------------------------------------------------------------

! IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)

  INTEGER, PARAMETER :: JSUP=9, JSEC0=3, JSEC1=40, JSEC2=4096, &
                        JSEC3=4, JSEC4=2, &
                        JELEM=160000,   JBUFL=100000, &
                        JBPW=32,    &
                        JWORK=4096000, JBYTE=80000

  INTEGER, PARAMETER :: MAX_PROF=1500000
  INTEGER, PARAMETER :: KELEM=20000
  INTEGER, PARAMETER :: KVALS=350000

  INTEGER :: KBUFF(JBUFL)
  INTEGER :: KSUP(JSUP), KSEC0(JSEC0), KSEC1(JSEC1)
  INTEGER :: KSEC2(JSEC2), KSEC3(JSEC3), KSEC4(JSEC4)
  INTEGER :: KTDLST(KELEM), KTDEXP(KELEM)
  INTEGER :: KBOXR(JWORK)
  INTEGER :: IROWBT(54), kbox11
  
  REAL*8 ::  VALS64(KVALS)
  REAL*8 ::  VALUES64(KVALS)
  REAL ::  VALS(KVALS)
  REAL ::  VALUES(KVALS)


  CHARACTER(LEN=64)  :: CNAMES(KELEM), CBOXN(JELEM)
  CHARACTER(LEN=24)  :: CUNITS(KELEM), CBOXU(JELEM)
  CHARACTER(LEN=80)  :: CVALS(KVALS)
  INTEGER            :: OUTUNIT,outunit_h,ih,iband

! ---------------------------------------------------------------------------

  INTEGER :: IERR,   FAIL1(50), FAIL2(50)
  INTEGER :: IDYMON(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  INTEGER :: JYEAR, JMON, JDAY, ILFN, ILFNZ, IDAY, idate, idatez
  INTEGER :: I1DVAR1, I1DVAR1_CL, I1DVAR1_Ns, I1DVAR1_CLD
  INTEGER :: I1DVAR2, I1DVAR2_CL, I1DVAR2_Ns, I1DVAR2_CLD
  INTEGER :: I3DVAR1, I3DVAR2
  INTEGER :: ITIM, IRET,  IUNIT, ICODE, IST, IEND, IK
  INTEGER :: iistmd, iiendmd
  INTEGER :: IROW, ICOL, ICOL1, IIST1, IIST3, IIEND1, IIEND3
  INTEGER :: ICOLST(5),  I, ICh, ICOLQI(5), icol_4dstart
  INTEGER :: KERR, KPMISS, KPRUS, KBUFL, KEL, KTDLEN, KTDEXL
  INTEGER :: KBOX, KAPP, KLEN, KN
  INTEGER :: NRECF1, NRECF2, NREC
  INTEGER :: je
  INTEGER :: bias_off = 113
  INTEGER :: obs_rad  = 137      ! row number for 1st observed radiance in analysis part
  INTEGER :: obs_bias  = 868*23+1
  INTEGER :: obs_dev   = 869*24+1
  INTEGER :: an_obs_dev   = 641
  INTEGER :: obs_chan  = 1 
  INTEGER :: max_chan_geos  = 4 ! maximal number of CSR channels from used geos satellites
  INTEGER :: pland     = 113 
  INTEGER :: ptskin     = 126
  INTEGER :: pt2m      = 168
  LOGICAL :: lfound_qi
  INTEGER :: iclear(max_channels) , icloud(max_channels), indobs(max_channels)
  INTEGER :: izen
  REAL    :: percloud(max_channels),perclear(max_channels)   ,&
             qi1(max_channels),qi2(max_channels),qitot(max_channels),stdv(max_channels)

  CHARACTER(LEN=80) :: YPFTABB
! CHARACTER(LEN=80) :: YPARMS, YPFTABB, YDEL
! CHARACTER(LEN=8)  :: YTABB
! CHARACTER(LEN=2)  :: YTIM(4) = (/'00','06','12','18'/)

  TYPE(BIAS) :: input_tovs

  REAL :: RDAY, MCLON, dummy

  INTEGER :: count = 1

  LOGICAL :: OPRT, OENC

!---------------------------------------------------------------------------
! INITIALIZE CONSTANTS AND VARIABLES.

  INTEGER :: nbytpw = jbpw/8
  INTEGER :: nvind = 2147483647
  INTEGER :: iobs = 0
  INTEGER :: npack = 0, n = 0
  INTEGER :: NR = 150
  INTEGER :: IZCOUNT1 = 0, IZCOUNT2 = 0
  REAL    :: RVIND = 1.7E38               ! missing data value (FB and output)
  LOGICAL :: lfirst = .TRUE.
  LOGICAL :: found_3d , found_4d
  LOGICAL :: LL4DVAR=.true.
  LOGICAL :: LLMISSING,LLBLACKLISTED,LLRDBREJ,LLREDUNDANT,LLPASSIVE,LL3VCHDONE &
               ,LLREJECTED,LLVERCO,LLFGREJECTED,LLUSED,LLACTIVE,LLVARQC_NOT_FLAGGED,LLVARQC_FLAGGED

  INTEGER ::    IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
               ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST &
               ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP &
               ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE &
               ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL &
               ,IANRSTF,IANDSTF,I3VDTEV,IANREV,IFGQCFL,IANQCFL,IPANREV,IPANRSTF

  INTEGER  :: ifsflag(max_channels),obs_date,obs_time,ISAT,irtype

!cck checks
  INTEGER, DIMENSION(10) :: icount_baddat= 0   ,&
                            icount_pass  = 0   ,&
                            icount_rej   = 0   ,&
                            icount_black = 0   ,&
                            icount_fgrej = 0   ,&
                            icount_rdbrej= 0   ,&
                            icount_var   = 0   ,&
                            icount_varrej= 0   ,&
                            icount_verco = 0   ,&
                            icount_act = 0     ,&
                            icount_used = 0
!cck checks

!---------------------------------------------------------------------------
! NAMELIST INPUT

! namelist input including iprepan, iesuite for fetching FB file from ECFS
! CHARACTER(LEN=4) :: CEXPT
! INTEGER ::  IVARQC, IMCIDAS, IESUITE, IPREPAN, &              ! Namelist
!             IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &  ! Variables
!             JX,ITIM0
! NAMELIST /INPUTS/ IVARQC, IMCIDAS, IESUITE, IPREPAN, CEXPT, &
!                   IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &
!                   RTOVS,ITIM0,SATS,IRTYPES,LL4dvar,IHOURLY

  LOGICAL :: RTOVS = .FALSE., LEARS = .FALSE.

  CHARACTER(LEN=45 ) :: CBODY(20), cmcidas
  CHARACTER(LEN=35 ) :: CHEAD,CTAIL
  INTEGER :: SATS(10),IRTYPES(10),IHOURLY(10)
  INTEGER ::  IVARQC, IMCIDAS, NUMSATS,                           & ! Namelist
              IYEAR0, IMON0, IDAY0, ITIM0,                        & ! start date
              IYEARZ, IMONZ, IDAYZ, ITIMZ, IDYINC,                & ! end date
              JX

  NAMELIST /INPUTS/ IVARQC, IMCIDAS, NUMSATS,                &
                    IYEAR0, IMON0, IDAY0, ITIM0, IHOURLY,    &
                    IYEARZ, IMONZ, IDAYZ, ITIMZ, IDYINC,     &
                    RTOVS,SATS,IRTYPES,LL4dvar,YPFTABB,      &
		    LEARS

!---------------------------------------------------------------------------
! BEGIN MAIN PROGRAM
!---------------------------------------------------------------------------
! Section 1a. Read namelist / initialisations
!---------------------------------------------------------------------------

  READ(5,INPUTS,END=100)
  100  CONTINUE
  print * ,' namelist inputs'
  WRITE(6,INPUTS  )
  print * ,' '

! set sensor type : sensor set to zero to allow similar treatment to HIRS
!---------------------------------------------------------------------------
  IRTYPE = 0

!---------------------------------------------------------------------------
! Section 1b. Open binary and McIDAS or ASCII output files
!---------------------------------------------------------------------------

! binary output files for decoded FB-information : 6 hour file
  DO i=1,numsats
     CALL OPEN_BIAS(UNIT=30+(i-1),MODE='NEW')
  ENDDO

  IF (IMCIDAS >= 1 .and. (IHOURLY(1) == 0 .or. IHOURLY(2) == 0) ) THEN
     OPEN(5000+irtype*100,FILE='mcidas_txt_meto')
  ENDIF

! create and write header line for McIDAS files ( currently for IMCIDAS <=2 )
  IF (IMCIDAS == 1) THEN

    CHEAD   ='DAY TIME IDN SCAN SEN SKIN LAT LON '
    CTAIL   =' '

    DO i=1,max_chan_geos
      WRITE(CBODY(i),1010) i,i,i,i,i
 1010 FORMAT('CH',i2.2,1x,'FI',i2.2,1x,'RD',i2.2,1x,'DI',i2.2,1x,'BI',i2.2)
    ENDDO
    PRINT *,CHEAD
    PRINT *,CBODY(1:max_chan_geos)
    WRITE(5000+irtype*100,'((a35),(20a25))')CHEAD,CBODY(1:max_chan_geos)

  ELSEIF (IMCIDAS == 2) THEN

    CHEAD   ='DAY TIME IDN LAT LON SURF ZANG '
!   CBODY(1)='CH01 DU01 DC01 AU01 AC01 CL01 CC01 SD01 FI01 '
!   CBODY(2)='CH02 DU02 DC02 CL02 CC02 SD02 FI02 '
    CTAIL   ='TS TTRO TSTR IWV'

    DO i=1,max_chan_geos
      WRITE(CBODY(i),'(6(2a,i2.2,1x))') 'CH',i,'DU',i,'DC',i,'CL',i,'CC',i,'SD',i
      WRITE(CBODY(i),'(a2,i2.2,1x,a2,i2.2,1x,a2,i2.2,1x,a2,i2.2,1x,a2,i2.2,1x,a2,i2.2)') 'CH',i,'DU',i,'DC',i,'CL',i,'CC',i,'SD',i
  1011 FORMAT('CH',i2.2,1x,'DU',i2.2,1x,'DC',i2.2,1x,'CL',i2.2,1x,'CC',i2.2,1x,'SD',i2.2)
! 1011 FORMAT(6(a2,i2.2,1x))
    ENDDO
    PRINT *,CHEAD
    PRINT *,CBODY(1:max_chan_geos)
    WRITE(5000+irtype*100,'(a35,1x,a45,1x,a35)')CHEAD,CBODY(1:max_chan_geos),CTAIL

  ENDIF

! hourly binary and ASCII-McIDAS output files for decoded FB-information: 6 1-hourly files
  DO i=1,numsats
    IF (IHOURLY(i) == 1) THEN
      itim=itim0
      DO ih=1,6
        WRITE(6,*) 'open binary output file for hour : ',itim
        CALL OPEN_BIAS(UNIT=1000+(i-1)*100+itim,MODE='NEW') 
        IF (IMCIDAS >= 1) THEN
           WRITE(cmcidas,'(a15,i2.2)') 'mcidas_txt_meto',itim
           OPEN(5000+irtype*100+itim,FILE=cmcidas)
           WRITE(5000+irtype*100+itim,'(a35,1x,a45,1x,a35)')CHEAD,CBODY(1:max_chan_geos),CTAIL
        ENDIF
        itim=MOD(itim+1,24)
      ENDDO
    ENDIF
  ENDDO

! some output to special files  
!---------------------------------------------------------------------------
! WRITE (7,201) IYEAR0,IMON0,IDAY0,IYEARZ,IMONZ,IDAYZ,IDYINC
! WRITE (8,201) IYEAR0,IMON0,IDAY0,IYEARZ,IMONZ,IDAYZ,IDYINC
! 201 FORMAT (/1X,' START  YEAR MONTH   DAY   END  YEAR MONTH   DAY', &
!             '  DAY INCREMENT'/1X,5X,3I6,6X,3I6,6X,I6)

!---------------------------------------------------------------------------
! Internal loop over dates (not needed currently when program is called
!          for one date only with FB fils provided externally)
!---------------------------------------------------------------------------
! JYEAR = IYEAR0
! JMON = IMON0
! JDAY = IDAY0
! ILFN = JYEAR*10000 + JMON*100 + JDAY
! WRITE (7,*) 'START DATE         ',ILFN
! WRITE (8,*) 'START DATE         ',ILFN
! ILFNZ = IYEARZ*10000 + IMONZ*100 + IDAYZ
! WRITE (7,*) 'END DATE           ',ILFNZ
! WRITE (8,*) 'END DATE           ',ILFNZ

! mainloop:&
!   DO IDAY=1,1

!     if(itim0 == 0)itim=1
!     if(itim0 ==  6)itim=2
!     if(itim0 == 12)itim=3
!     if(itim0 == 18)itim=4

      I1DVAR1 = 0
      I1DVAR1_CL = 0
      I1DVAR1_Ns = 0
      I1DVAR1_CLD = 0
      I1DVAR2 = 0
      I1DVAR2_CL = 0
      I1DVAR2_Ns = 0
      I1DVAR2_CLD = 0
      I3DVAR1 = 0
      I3DVAR2 = 0
      FAIL1 = 0
      FAIL2 = 0

!---------------------------------------------------------------------------
!     OPEN FEEDBACK FILES CONTAINING BUFR DATA
!---------------------------------------------------------------------------
!     WRITE (YTABB,'(i8)') ILFN
!     YPFTABB = 'prss'//YTABB//YTIM(ITIM)
! no longer needed : fetch feedback file from ECFS
! -> if needed again, do this rather on script level !!
! IF (IPREPAN == 0 .AND. IESUITE == 0 ) CEXPT='0001'    ! OPS
! IF (IPREPAN == 0 .AND. IESUITE == 1 ) CEXPT='0011'    ! OPS
! IF (IPREPAN == 0 .AND. IESUITE == 2 ) CEXPT='0012'    ! OPS
! IF (IPREPAN == 0 .AND. IESUITE == 3 ) CEXPT='0013'    ! OPS
! IF (IPREPAN /= 1) THEN       ! OPS or esuite
!   YPARMS = 'ENV=$HOME/.kshrc ksh ecp  ec:/emos/an/'//CEXPT//'/'&
!    //YTABB(1:6)//'/'//YTABB(7:8)//YTIM(ITIM)//'/fbgeos '//YPFTABB
! ELSE
!   YPARMS = 'ENV=$HOME/.kshrc ksh ecp ec:/prepan/'//CEXPT//'/' &   ! prepan
! ENDIF
!     YDEL = 'rm '//YPFTABB                ! con't forget CALL SYSTEM(YDEL)
!     PRINT * ,' ECFILE IN    ',YPARMS
!     CALL SYSTEM(YPARMS)
!     PRINT * ,' ECFILE PARMS ',YPARMS
!---------------------------------------------------------------------------

      IRET = 0
      PRINT * ,' OPENING FILE ',YPFTABB
      CALL PBOPEN(IUNIT,YPFTABB,'r',IRET)
      IF (IRET == -1) PRINT *,'open failed'
      IF (IRET == -2) PRINT *,'Invalid file name'
      IF (IRET == -3) PRINT *,'Invalid open mode specified'

!---------------------------------------------------------------------------
! READ and DECODE FB-BUFR file
!---------------------------------------------------------------------------
! Section 2. Read one BUFR, expand it
!---------------------------------------------------------------------------
!     SET REQUEST FOR EXPANSION.
      OPRT = .FALSE.
      OENC = .FALSE.
      OPRT = .TRUE.
      ICODE = 0
      NR = 1
      kerr = 0
      KPMISS = 1         ! Set variable to pack big values as missing value indicator
      KPRUS = 0

! READ BUFR MESSAGE.
!---------------------------------------------------------------------------
      NRECF1 = 0
      NRECF2 = 0
      NREC = 0

readloop:&               ! read until end of file is found : iret=-1
        DO
  
          NREC = NREC+1
          IERR = 0
          KBUFL = 0
          IRET = 0
          CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
          IF (IRET == -1) EXIT readloop
          IF (IRET == -2) STOP 'File handling problem'
          IF (IRET == -3) STOP 'Array too small for product'
  
          KBUFL = KBUFL/nbytpw + 1
          N = N+1
          IF (N < NR) CYCLE readloop

! EXPAND BUFR MESSAGE.
!---------------------------------------------------------------------------
  
          CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)
          IF (KERR /= 0) THEN
            PRINT *,'Error in BUS012: ',KERR
            PRINT *,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
            KERR = 0
            CYCLE readloop
          ENDIF
          IF (KSUP(6) > 1) THEN
            KEL = KVALS/KSUP(6)
            IF(KEL.GT.KELEM) KEL=KELEM
            CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
                        KEL,CNAMES,CUNITS,KVALS,VALUES64,CVALS,IERR)

          ELSE
            KEL = KELEM
            CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4, &
                        KEL,CNAMES,CUNITS,KVALS,VALUES64,CVALS,IERR)
          ENDIF
          IF (IERR /= 0) THEN
            IF (ierr == 45) CYCLE readloop
            IF (ierr == 2) ierr = 0
            CALL EXIT(2)
          ENDIF

          iobs = iobs + ksec3(3)     ! number of subsets in current report
          npack = npack + 1

! DATA DESCRIPTORS
!---------------------------------------------------------------------------
  
!         CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
!         IF (KERR /= 0) CALL EXIT(2)

          CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
          IF (KERR /= 0) CALL EXIT(2)
!         IF(nrec == 1 )THEN
!            print * ,' bufrx  ',KEL
!            do  IROW = 1,KEL 
!                print '(i6,f10.3,i12)',irow,values(irow),ktdexp(irow)
!            enddo 
!          endif

!---------------------------------------------------------------------------
! Section 3. Extract analysis flags, find pointers to ANA data columns...
!---------------------------------------------------------------------------
   
          IST = 1
          IEND =ksec3(3)               ! corrected 27 Jan 2003
!         IF (iend > ksec3(3)) iend = ksec3(3)        ! Resolve bit maps
          ICODE = 0                                   ! Print data
          IF (KSEC1(7) == 89) THEN
            pland = 113
            ptskin = 126
            pt2m = 118
            iclear(1) = 33
            iclear(2) = 38
            iclear(3:27) = 0
            icloud(1) = 32
            icloud(2) = 37
            icloud(3:27) = 0
            indobs(1) = 72
            indobs(2) = 80
            indobs(3:27) = 0
            izen = 20
            bias_off = 113
          ELSEIF (KSEC1(7) == 189) THEN
            pland = 192
            ptskin = 194
            pt2m = 197
            DO ICh=1,8
              IClear(ICh) = 39 + ICh * 5
              ICloud(ICh) = 38 + ICh * 5
              IndObs(ICh) = 119 + ICh * 8
            END DO
            iclear(9:27) = 0
            icloud(9:27) = 0
            indobs(9:27) = 0
            izen = 23
            bias_off = 192
          ELSE
            print *,'Unsupported BUFR subtype: ',KSEC1(7)
          ENDIF
  
          VALUES(1:KTDEXL*KSEC3(3))=VALUES64(1:KTDEXL*KSEC3(3))
getdata:&                     ! get subsections of the BUFR message
          DO IK=IST, IEND
  
            CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES64, &
                       KBOX,KAPP,KLEN,KBOXR,VALS64,CBOXN,CBOXU,IERR)

            DO JE=1,KTDEXL
               IF(KTDEXP(JE).EQ.033220) IPANREV=JE
               IF(KTDEXP(JE).EQ.033233) IPANRSTF=JE
            ENDDO
         
            VALS(1:KLEN*KAPP)=VALS64(1:KLEN*KAPP)

!---------------------------------------------------------------------------
! Section 3a. Get q/c pointers
!---------------------------------------------------------------------------

            CALL APP3V(LL4DVAR,NVIND,RVIND &
                    ,JELEM,KVALS,KAPP,KBOX,KLEN,KBOXR,VALS &
                    ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                    ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST &
                    ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP &
                    ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE &
                    ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)

            IF(LLFAIL.ne.0) THEN
               WRITE(6,'(1X,A,3I6,1X,A8,2F8.2)') &
                       ' No feedback in report number: ',IK,IERR 
            ENDIF
!ck
!           WRITE(6,*) ' Report number: ',IK,N,IERR                &
!                      ,vals(7), vals(12+6),vals(13+6)
!           PRINT *,klen
!           WRITE(6,*)   IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL   &
!               ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST          &
!               ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP              &
!               ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE                &
!               ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER
!ck

! control satellite number, set output unit (for total 6h (and hourly output file))
!   in case of hourly output file 00 UTC contains data 23.01 ... 00.00
!                                 01 UTC contains data 00.01 ... 01.00
!-------------------------------------------------------------------------------

! THIS IS A SATELLITE DEPENDANT HARDCODED MESS WHICH SHOULD BE REMOVED AND
! PUT INTO A SCRIPT WHEN I GET TIME! MDES

            isat=vals(7)
            IF (isat >=  50 .and. isat <= 54 ) obs_chan=2   ! METEOSAT
            IF (isat >=  55 .and. isat <= 58 ) obs_chan=8   ! MSG
            IF (isat >=  59 .and. isat <= 60 ) obs_chan=2   ! MSG
            IF (isat >= 250 .and. isat <= 260 ) obs_chan=4  ! GOES
            IF (isat >=  71 .and. isat <=  74 ) obs_chan=8  ! MSG
            IF (isat ==  171) obs_chan=4                    ! MTSAT
            ih=NINT(vals(9+6))    ! hour
! In case of hourly monitoring, data it assigned to file for end of obs-hour
! METEOSAT : at the full hour, e.g. data of 4 UTC in file ih=4
!            rapid scans: data from e.g. 3.01...4 UTC in file hour=4
            IF ((isat >=  50 .and. isat <= 60 .and. vals(10+6) > 0.) .OR. &
                (isat >=  71 .and. isat <= 74 .and. vals(10+6) > 0.)) THEN
                ih=NINT(vals(9+6))+1 
                IF (ih == 24) ih=00
! MTSAT : at the full hour, e.g. data of 4 UTC in file ih=4
!            rapid scans: data from e.g. 3.01...4 UTC in file hour=4
            ELSEIF (isat == 171) THEN
                ih=NINT(vals(9+6))+1 
                IF (ih == 24) ih=00
! GOES-10  : between hh.0 and hh.25, e.g. data of 3.24 UTC in file ih=4
            ELSEIF (isat == 254 .and. vals(10+6) > 0.) THEN
                ih=NINT(vals(9+6))+1 
                IF (ih == 24) ih=00
! GOES-09  : between hh.25 and hh.49 or hh.13 and hh.37.
            ELSEIF (isat == 253) THEN
              ih=NINT(vals(9+6) + vals(10+6)/60.0)
              IF (ih == (itim0-1) ) ih=itim0
              IF (ih == 24) ih=00
! GOES-08  : between hh.45 and hh+1.09, mapped to one hour (no cut of image):
! and        e.g. data of 3.45 UTC and 4.05 UTC in file ih=4
! GOES-12    put GOES-08 data at start of fb-file into first file: following
!           program may then decide what to do further (using hh.min info)
            ELSEIF (isat == 252 .or. isat == 256 .or. isat == 257) THEN
                ih=NINT(vals(9+6) + vals(10+6)/60.)
                IF (ih == (itim0-1) ) ih=itim0
                IF (ih == 24) ih=00
! GOES-11  : between hh.0 and hh.25, e.g. data of 3.24 UTC in file ih=4
            ELSEIF (isat == 255 .and. vals(10+6) > 0.) THEN
                ih=NINT(vals(9+6))+1 
                IF (ih == 24) ih=00
            ENDIF

            outunit   = 0
            DO i=1,numsats
               IF(isat == sats(i) .and. irtype == irtypes(i) ) THEN
                  IF (IHOURLY(i) == 0) THEN
                     outunit   = 29 + i
                     ih=-1
                  ELSE
                     outunit   = 29 + i
                     outunit_h = 1000+(i-1)*100 + ih
                     ih=1                     ! flag for hourly output
                  ENDIF
               ENDIF
            ENDDO
            if ( outunit == 0 )cycle

! control output
            IF (LFIRST) THEN                      ! First get pointers to radiances
              CALL BUPRTBOX(KBOX,KAPP,KLEN,KBOXR,VALS64,CBOXN,CBOXU)
              kbox11=0        
              print * ,' bufr ',KBOX,KAPP,KLEN,ik,nrec,iend
!             do  ICOL = 1, KAPP   

                 print * ,' collumn ', icol
                 print * ,IA3VFIFL,' 1  KA3VFIFL               ! Final QC Flag '
                 print * ,IA3VFGFL,' 2  KA3VFGFL               ! Fg QC flag'
                 print * ,' 3 KA3VDPFL               ! Departure flag'
                 print * ,' 4 KA3VQCFL               ! VarQC flag'
                 print * ,IA3VBLFL,' 5  KA3VBLFL               ! Blacklist flag'
                 print * ,' 6 KA3VDTEV               ! Datum event flags'
                 print * ,' 7 KA3VBLEV               ! Blacklist event'
                 print * ,' 8 KA3VSYDTEV             ! SYNOP datum status event'
                 print * ,' 9 KA3VDTSTD              ! Datum status'
                 print * ,IA3VHRFGDEP,' 10   KA3VHRFGDEP   ! High resolution FG departure  (Before Ts and Tstratosphere replaced)'
                 print * ,IA3VFC1DEP,'  11   KA3VFC1DEP    ! High resolution FG departure  (After ..)'
                 print * ,' 12 KA3VFC2DEP             ! Low resolution Obs-FG'
                 print * ,' 13 KA3VLRANDEP            ! Low resolution Obs-AN'
                 print * ,IA3VHRANDEP,'  14 KA3VHRANDEP            ! High resolution Obs-AN'
                 print * ,' 15 KA3VPGE                ! Probability of Gross error (VarQC output)'
                 print * ,IA3VFGER,'  16 KA3VFGER               ! FG error'
                 print * ,IA3VOBER,'  17 KA3VOBER               ! Observation error'
                 print * ,' 18 KA3VPEER               ! Persistance error'
                 print * ,' 19 KA3VFIER               ! Final observation error'
                 print * ,' 20 KA3VREER               ! Representativeness error'

                 print *  &
                   ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
                   ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST &
                   ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP &
                   ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE &
                   ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL

              ENDIF

! loops for info print
!             do  IROW = 1, KLEN 
!                 kbox11=kbox11+1 
!                 if(irow.le.kbox)print "(3i8,f10.2,2(a))"  ,irow ,kbox11,KBOXR(kbox11),vals(kbox11)
!             enddo 
!             do  I = 1, KBOX11
!                 irow=25*868+i
!                 print '(2I8,F10.2,I8,F10.2,I8)' , &
!                      irow,KBOXR(irow),vals(irow),ktdexp(irow),VALUES(irow),iend
!             enddo

!---------------------------------------------------------------------------
! Section 3b. Get row pointers to brightness temperature
!---------------------------------------------------------------------------
              kn = 0
              DO IROW = 1, KLEN                
                IF (KBOXR(IROW) == 12062) THEN 
                  kn = kn +1
                  IROWBT(kn) = IROW
!                 print * ,' 12062 ', kn ,IROWBT(kn)
                ENDIF
              ENDDO
  
! Get 1dvar/3dvar pointers 
              iist1 = irowbt(1)          
              iiend1 = irowbt(2)
              iist3 = irowbt(1)  
!             iiend3 = irowbt(20)
              iiend3 = iist3 + obs_chan-1
!             iistmd = irowdt(2)
!             iiendmd = irowdt(kn-1)-1
              if(lfirst)WRITE(6,*)' 1DVAR start end rows=',iist1,iiend1
              if(lfirst)WRITE(6,*)' 3/4DVAR start end rows of data=',iist3,iiend3,' obs_chan ',obs_chan
!             if(lfirst)WRITE(6,*)' Background start end rows     =',iistmd,iiendmd

! test : extend lfirst loop over column search
!             LFIRST = .FALSE.

!---------------------------------------------------------------------------
! Section 3c. Search the column indicators for vals array for the different info
!---------------------------------------------------------------------------
              found_3d = .FALSE.
              found_4d = .FALSE.
colloop3d:&
              DO ICOL = 1,KAPP                    ! Now see if 3DVAR columns.......       
                 IF((VALS(1+(ICOL-1)*KLEN) == 225000.0) .AND. &
                    (VALS(3+(ICOL-1)*KLEN) == 61.0) .AND. &
                    (VALS(4+(ICOL-1)*KLEN) == 32.0)) THEN
                  DO IROW = iist3 , iiend3
!                   IF (KBOXR(IROW+(ICOL-1)*KLEN) == 225255) THEN
                    IF (KBOXR(IROW+(ICOL-1)*KLEN) == KBOXR(IROW)) THEN
                      WRITE(6,*) ICOL,IROW
                      ICOLST(1) = ICOL-1            ! 3dvar column offsets
                      ICOLST(2) = ICOL
                      ICOLST(3) = ICOL+1
                      ICOLST(4) = ICOL+2
                      ICOLST(5) = ICOL+3
                      found_3d = .TRUE.
                      EXIT colloop3d
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO colloop3d

              IF(.NOT.found_3d)THEN            ! See if 4DVAR
colloop4d:&
              DO ICOL = 1,KAPP                    ! Now see if 4DVAR columns.......       
                 IF((VALS(1+(ICOL-1)*KLEN) == 225000.0) .AND. &
                    (VALS(3+(ICOL-1)*KLEN) == 65.0) ) THEN
                    found_4d = .TRUE.
                    icol_4dstart=ICOL-1
                    if(lfirst) print * ,' found 4d-var columns, start at ',icol_4dstart

                  DO IROW = iist3 , iiend3
!                   IF (KBOXR(IROW+(ICOL-1)*KLEN) == 225255) THEN
                    IF (KBOXR(IROW+(ICOL-1)*KLEN) == KBOXR(IROW)) THEN
!                     IF(lfirst) WRITE(6,*) '   found 4dvar data ',ICOL,IROW

col4dvar:&                      
                      DO ICOL1 = icol_4dstart,KAPP               
!                       if(lfirst)print * , '4dvar search ',ICOL1 
                        IF ((VALS(1+(ICOL1)*KLEN) == 225000.0) .AND. &
                            (VALS(3+(ICOL1)*KLEN) == 65.0) ) THEN

                           IF (VALS(4+(ICOL1)*KLEN) == 39.0) THEN
                               ICOLST(1)=ICOL1+1       ! later ICOLST(1)-1 is used....
                               if(lfirst) print * ,' found bias corr at column:',ICOL1

                           ELSEIF(VALS(4+(ICOL1)*KLEN) == 32.0 ) THEN
                               ICOLST(2)=ICOL1+1       ! later ICOLST(2)-1 is used....
                               if(lfirst) print * ,' found OBS-FG  at column:',ICOL1

                           ELSEIF ((VALS(4+(ICOL1)*KLEN) == 33.0) .AND. &
                                   (VALS(5+(ICOL1)*KLEN) == 9.0) .AND. &
                                   (VALS(6+(ICOL1)*KLEN) == 999.0)) THEN
                               ICOLST(5) = ICOL1
                               if(lfirst) print * ,' found OBS-AN  at column:',ICOL1
                           ENDIF
                        ENDIF
                      ENDDO col4dvar
                      EXIT colloop4d
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO colloop4d
             ENDIF

!               
             IF (.NOT. found_3d ) THEN
                if(lfirst)WRITE(6,*)' Warning : 3DVAR column offsets NOT found'
             ENDIF
             IF (.NOT.  found_4d) THEN
                if(lfirst)WRITE(6,*)' Warning : 4DVAR column offsets NOT found'
             ENDIF
             IF(FOUND_3D.and.lfirst) WRITE(6,*)' 3DVAR FEEDBACK FILE'
             IF(FOUND_4D.and.lfirst) THEN
                 WRITE(6,*)' 4DVAR FEEDBACK FILE'
                 ICOLST(3)=-9
                 ICOLST(4)=-9
             ENDIF
             if(lfirst)WRITE(6,*)' COLUMN OFFSETS ',ICOLST(1),ICOLST(2),ICOLST(3),ICOLST(4) &
                ,ICOLST(5)

!---------------------------------------------------------------------------
! Section 3d. Loop over data items (all channels) and extract analysis QC flags
!---------------------------------------------------------------------------
    do jx=iist3,iiend3
 
! -- missing data
        LLMISSING= &
              VALS(Jx+(IA3VBLFL-1)*KLEN).EQ.RVIND &
         .OR. VALS(jx+(IA3VDTEV-1)*KLEN).EQ.RVIND &
         .OR. VALS(jx+(IA3VDTST-1)*KLEN).EQ.RVIND &
         .OR. VALS(jx+(IA3VHRANDEP-1)*KLEN).EQ.RVIND
!       IF(LLMISSING) CYCLE getdata
! --  blacklisted data.
        IANRSTF=NINT(VALUES(IPANRSTF+(IK-1)*KEL))
        IANDSTF=NINT(VALS(jx+(IA3VDTST-1)*KLEN))
        LLBLACKLISTED=IBITS(IANDSTF,4,1).EQ.1 .OR. &
                      IBITS(IANRSTF,4,1).EQ.1

! --  RDB-rejected data.
        I3VDTEV=NINT(VALS(jx+(IA3VDTEV-1)*KLEN))
        LLRDBREJ=IBITS(I3VDTEV,04,1).EQ.1

! --  redundant data.
        IANREV=NINT(VALUES(IPANREV+(IK-1)*KEL))
        LLREDUNDANT=IBITS(I3VDTEV,13,1).EQ.1 &
            .OR.   IBITS(I3VDTEV,14,1).EQ.1 &
            .OR.   IBITS(I3VDTEV,18,1).EQ.1 &
            .OR.   IBITS(IANREV,10,1).EQ.1  

! --  passive data.
        LLPASSIVE=IBITS(IANDSTF,2,1).EQ.1

! -- Analysis and fg check flags.
        IFGQCFL=NINT(VALS(jx+(IA3VFGFL-1)*KLEN))
        IANQCFL=NINT(VALS(jx+(IA3VQCFL-1)*KLEN))

! -- VarQC check done if datum event 27 set. Skip if not.
        LL3VCHDONE=IBITS(I3VDTEV,27,1).EQ.1

! -- rejection flag
        LLREJECTED=IBITS(IANDSTF,3,1).EQ.1

! -- check on vertical consistency
        LLVERCO=LLREJECTED .AND. IBITS(I3VDTEV,22,1).EQ.1

! -- FG rejection?
        LLFGREJECTED=(LLREJECTED .AND. (IFGQCFL.EQ.2 .OR. IFGQCFL.EQ.3)) &
            .OR.   LLVERCO

! -- Data by VarQC rejection flags.
        LLVARQC_FLAGGED=IANQCFL.NE.0
        LLVARQC_NOT_FLAGGED=.NOT.LLVARQC_FLAGGED

! -- Active?
        LLACTIVE=.false.
        IF(.NOT.LLFGREJECTED) THEN
          LLACTIVE=IBITS(IANDSTF,1,1).EQ.1
        ENDIF

! -- Used?
        LLUSED=LLACTIVE .AND. .NOT.LLREJECTED

!  save channel q/c for later use in monitoring
!---------------------------------------------
        ifsflag(jx-iist3+1) = 0
        IF(LLPASSIVE)      ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) +1000000
        IF(LLBLACKLISTED)  ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) + 100000
        IF(LLRDBREJ)       ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) +  10000
        IF(LLFGREJECTED)   ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) +   1000
        IF(LLREDUNDANT)    ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) +    100
        IF(LLVARQC_FLAGGED)ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) +     10*IANQCFL
        IF(LLUSED) THEN
                           ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) +      1
        ELSEIF(LLACTIVE) THEN
                           ifsflag(jx-iist3+1) = ifsflag(jx-iist3+1) +      2
        ENDIF

! count data only for WV channel : 
        IF (jx == iist3 ) THEN
           DO i=1,numsats
              IF(isat == sats(i) .and. irtype == irtypes(i) ) THEN
                IF(LLBLACKLISTED) icount_black(i)=icount_black(i)+1
                IF(LLPASSIVE)     icount_pass(i)=icount_pass(i)+1
                IF(LLACTIVE)      icount_act(i)=icount_act(i)+1
                IF(LLUSED)        icount_used(i)=icount_used(i)+1
                IF(LLRDBREJ)      icount_rdbrej(i)=icount_rdbrej(i)+1
                IF(LLREJECTED)    icount_rej(i)=icount_rej(i)+1
                IF(LLVERCO)       icount_verco(i)=icount_verco(i)+1
                IF(LLFGREJECTED)  icount_fgrej(i)=icount_fgrej(i)+1
                IF(LL3VCHDONE)    icount_var(i)=icount_var(i)+1
                IF(LLVARQC_FLAGGED) icount_varrej(i)=icount_varrej(i)+1
             ENDIF
           ENDDO
        ENDIF
    enddo         ! end of loop over all channels in one BUFR message



!---------------------------------------------------------------------------
! Section 3e. Extract the needed data : observations and departures, bias
!---------------------------------------------------------------------------
! row indicator to extract rad bias
    obs_rad=iist3
    obs_bias=obs_rad+((ICOLST(1)-1)*KLEN)

! row indicator to extract rad background dep 
    obs_dev =obs_rad+((ICOLST(2)-1)*KLEN)

! row indicator to extract rad anal dep 
    an_obs_dev =obs_rad+((ICOLST(5))*KLEN)

! get the obs/departure/bias information from the BUFR
! deviations in input_tovs are then uncorrected values (bias corr. is removed) !!
    input_tovs = UNBUFR_BIAS(obs_rad,obs_rad+obs_chan-1,   &
                             obs_bias,obs_bias+obs_chan-1, &
                             obs_dev,obs_dev+obs_chan-1 , &
                             an_obs_dev,an_obs_dev+obs_chan-1 , &
                             pland,ptskin,pt2m,klen,vals)
          
! load ifsflags into output array
    do jx=1,obs_chan
       input_tovs%header(21+jx)=float(ifsflag(jx))
    enddo

!  get additional bias section from fb
    input_tovs%bias_section(1:max_bias_section)=vals(bias_off:bias_off+max_bias_section-1)

! set missing data and bad data to missing
    DO jx=1,obs_chan
       IF(input_tovs%brig_temp(jx) < 150. .or. input_tovs%brig_temp(jx) > 400. ) THEN
          input_tovs%brig_temp(jx) = RVIND
          input_tovs%deviation(jx) = RVIND
          input_tovs%an_deviation(jx) = RVIND
          input_tovs%bias_corr(jx) = RVIND
          IF (jx == 1) THEN
             DO i=1,numsats
                IF(isat == sats(i) .and. irtype == irtypes(i) ) &
                   icount_baddat(i)=icount_baddat(i)+1
             ENDDO
          ENDIF
       ENDIF
    ENDDO

!---------------------------------------------------------------------------
! Section 4. Search quality information: %clear, %cloud, stdv(TB)
!---------------------------------------------------------------------------
   IF (lfirst) THEN

              lfound_qi = .FALSE.

              ICOLQI = 0
get_col1 :    DO ICOL = 1,KAPP   
                 IF(VALS(1+(ICOL-1)*KLEN) == 222000.0) THEN
                   ICOLQI(1)=ICOL
                   PRINT *,'found start of QC columns',ICOLQI(1)
                   lfound_qi = .true.
                   EXIT get_col1
                 ENDIF
              ENDDO get_col1

! search_qi : DO IROW = iist3 , iiend3
                 DO ICOL1 = ICOLQI(1),KAPP               
                    IF((VALS(1+(ICOL1-1)*KLEN) == 222000.0) .AND. &
                       (VALS(3+(ICOL1-1)*KLEN) == 1.0)) THEN
                        IF (ICOLQI(2) == 0) THEN
                            ICOLQI(2) = ICOL1
                            PRINT *,'found QC-col 1',ICOLQI(2)
                        ELSE 
                            ICOLQI(3) = ICOL1
                            PRINT *,'found QC-col 2',ICOLQI(3)
                        ENDIF
                    ELSEIF ((VALS(1+(ICOL1-1)*KLEN) == 224000.0) .AND. &
                        (VALS(3+(ICOL1-1)*KLEN) == 1.0) .AND. &
                        (VALS(4+(ICOL1-1)*KLEN) == 10.0)) THEN
                        IF (ICOLQI(4) == 0) THEN
                            ICOLQI(4) = ICOL1
                            PRINT *,'found stdv-col',ICOLQI(4)    ! stdv(TB)
                        ENDIF
                    ENDIF
                 ENDDO 
!                EXIT search_qi
!            ENDDO search_qi
             IF (.NOT. lfound_qi) THEN
                WRITE(6,*)' Warning no  QI column offsets not found'
                STOP
             ENDIF
             PRINT *,'Found QI column offsets :',ICOLQI(2),ICOLQI(3),ICOLQI(4)
             LFIRST = .FALSE.
   ENDIF

!---------------------------------------------------------------------------
! Section 4a. Get information on %clear,%cloudy,stdv(TB) and QIs, zangle
!---------------------------------------------------------------------------
! get obs (row corrections to fetch the different QI's are due to
! 'unorthodox' BUFR encoding. To be corrected with the Nov2001 edition of BUFR
   DO jx=1,obs_chan
      qi1(jx)  =vals( indobs(jx) -1+(ICOLQI(2)-1)*KLEN )
      qi2(jx)  =vals( indobs(jx)   +(ICOLQI(2)-1)*KLEN )
      qitot(jx)=vals( indobs(jx) -2+(ICOLQI(2)-1)*KLEN )
      stdv(jx) =vals( indobs(jx)   +(ICOLQI(4)-1)*KLEN )
      IF ((vals(iclear(jx)) <= 100.0) .AND. (vals(iclear(jx)) > 0.0)) THEN
        perclear(jx)=vals(iclear(jx))
        percloud(jx)=vals(icloud(jx))
      ELSE
        perclear(jx)= 0.0
        percloud(jx)= 100.0
      ENDIF
!     PRINT *,qi1(jx),qi2(jx),qitot(jx),stdv(jx)
   ENDDO

! store clear/cloud (and stdv) info into temperature/humidity levels for IR/WV
!  input_tovs%n_temp_levels = 3
!  -> to store all info, 6 levels needed, def in mod_rad_bias .... concerns also
!     other satellite data .... nasty change
   IF (input_tovs%n_temp_levels < 3 ) STOP 'problem to store cloud/QI info !!'
   input_tovs%mod_dry(1) = perclear(2)
   input_tovs%mod_dry(2) = percloud(2)
   input_tovs%mod_dry(3) = stdv(2)
!  input_tovs%mod_dry(4) = qi1(2)
!  input_tovs%mod_dry(5) = qi2(2)
!  input_tovs%mod_dry(6) = qitot(2)

!  input_tovs%n_hum_levels = 3
   IF (input_tovs%n_hum_levels < 3 ) STOP 'problem to store cloud/QI info !!'
   input_tovs%mod_hum(1) = perclear(1)
   input_tovs%mod_hum(2) = percloud(1)
   input_tovs%mod_hum(3) = stdv(1)
!  input_tovs%mod_hum(4) = qi1(1)
!  input_tovs%mod_hum(5) = qi2(1)
!  input_tovs%mod_hum(6) = qitot(1)

! zenith angle stored into surface pressure !!
   input_tovs%P_surf = vals(izen)      ! zenith_angle

!---------------------------------------------------------------------------
! Section 5. Output of decoded data to binary and ascii files
!---------------------------------------------------------------------------
!  print data example for two pieces of data
!---------------------------------------------------------------------------
    IF (count < 2  ) THEN
       CALL PRINT_BIAS(input_tovs)
       count = count + 1
    ENDIF

!---------------------------------------------------------------------------
! Section 5a. For McIdas - overlay 
!             Note : McIDAS requires reversed signs for longitude
!---------------------------------------------------------------------------
! get date/time
!   obs_date=mod(input_tovs%year*10000+input_tovs%month*100+input_tovs%day,1000000)
!   obs_time=input_tovs%hour*10000+input_tovs%min  *100+input_tovs%sec
!   if(obs_time .le. 0)obs_time=0 

  IF (IMCIDAS == 1) THEN
    i=5000+irtype*100
    IF (ih == 1) i=i+input_tovs%hour

    mclon=-input_tovs%long
    if(mclon < -180. )mclon=mclon + 360.

    write(i,'(2i2.2,i4,3i5,3f7.2,20(i3,1x,i7,3f7.2))')  &
       input_tovs%month,input_tovs%day,input_tovs%hour,&
       isat,int(input_tovs%scan_pos),input_tovs%land  ,&
       input_tovs%T_skin,input_tovs%lat,mclon,         &
       (jx,ifsflag(jx),                               &
       input_tovs%brig_temp(jx),                       &
       input_tovs%deviation(jx)-input_tovs%bias_corr(jx), &
       input_tovs%bias_corr(jx),                      &
       jx=1,obs_chan)

! output for QI, clear/cloud info...
  ELSEIF (IMCIDAS == 2) THEN
    i=5000+irtype*100
    IF (ih == 1) i=i+input_tovs%hour

    mclon=-input_tovs%long
    if(mclon < -180. )mclon=mclon + 360.

    write(i,1300) &
       input_tovs%year,input_tovs%month,input_tovs%day,input_tovs%hour,isat ,& !sat, date, time
       input_tovs%lat,mclon,input_tovs%land,input_tovs%P_surf    ,& ! la,lo,ls,zangle
       (input_tovs%brig_temp(jx),input_tovs%deviation(jx)  ,& ! obs, obs-fg
        input_tovs%deviation(jx)-input_tovs%bias_corr(jx)  ,& ! obs-fg bias corrected
        input_tovs%an_deviation(jx)                        ,& ! obs-an
        input_tovs%an_deviation(jx)-input_tovs%bias_corr(jx)  ,& ! obs-an bias corrected
        perclear(jx),percloud(jx),stdv(jx),ifsflag(jx)     ,& ! clear,cloud,stdv(TB)
        jx=1,1)                                            ,& !
       (input_tovs%brig_temp(jx),input_tovs%deviation(jx)  ,& ! obs, obs-fg
        input_tovs%deviation(jx)-input_tovs%bias_corr(jx)  ,& ! obs-fg bias corrected
        perclear(jx),percloud(jx),stdv(jx),ifsflag(jx)     ,& ! clear,cloud,stdv(TB)
        jx=2,2)                                            ,& !
        input_tovs%bias_section(9:12)                         ! bias-pred :
                                                         ! T300-1000,T50-100,Tskin,IWV
1300 FORMAT(i4,2i2.2,1x,i2.2,1x,i3,1x,f6.2,f7.2,1x,i2,f5.1 ,& ! isat to land
            ( 5(1x,f6.1),2(1x,f5.1),1x,f4.1,1x,i7)        ,& ! obs to flag per chan WV
            ( 3(1x,f6.1),2(1x,f5.1),1x,f4.1,1x,i7)        ,& ! obs to flag per chan IR
            1x,f6.1,1x,f6.1,1x,f6.1,1x,f6.1,1x,f5.1)  ! tskin, bias predictors
!---------------------------------------------------------------------------
! Section 5b. Other ASCII output (different format than mcidas, true lon)
!---------------------------------------------------------------------------
  ELSEIF (IMCIDAS == 10) THEN
    i=5000+irtype*100
    IF (ih == 1) i=i+input_tovs%hour
    write(i,1100) &
       isat,input_tovs%year,input_tovs%month,input_tovs%day,input_tovs%hour,&
       input_tovs%lat,input_tovs%long,input_tovs%land   ,&
       (input_tovs%brig_temp(jx)                      ,&
        input_tovs%brig_temp(jx)-input_tovs%deviation(jx) ,&
        input_tovs%deviation(jx),input_tovs%an_deviation(jx) ,&
        input_tovs%bias_corr(jx)                          ,&
        jx=1,obs_chan)                                    ,&
       input_tovs%T_skin,input_tovs%bias_section(9:12)
1100 FORMAT(i3,1x,i4,3i2.2,1x,f6.2,f7.2,1x,i2,   & ! isat to land
            2(1x,f6.1,1x,f6.1,1x,2f10.5,1x,f4.1),     & ! obs to bcor
            1x,f6.1,1x,f6.1,1x,f6.1,1x,f6.4,1x,f5.1)  ! tskin, bias predictors

! output for QI, clear/cloud info...
  ELSEIF (IMCIDAS == 11) THEN
    i=5000+irtype*100
    IF (ih == 1) i=i+input_tovs%hour
    write(i,1200) &
       isat,input_tovs%year,input_tovs%month,input_tovs%day,input_tovs%hour,&
       input_tovs%lat,input_tovs%long,input_tovs%land,input_tovs%P_surf    ,&
       (input_tovs%brig_temp(jx),input_tovs%deviation(jx)  ,& ! obs, obs-fg
        input_tovs%deviation(jx)-input_tovs%bias_corr(jx)  ,& ! obs-fg bias corrected
        perclear(jx),percloud(jx),stdv(jx)                 ,& ! clear,cloud,stdv(TB)
        jx=1,obs_chan)                                   
1200 FORMAT(i3,1x,i4,3i2.2,1x,f6.2,f7.2,1x,i2,f5.1,    & ! isat to land
            2( 3(1x,f6.1),2f5.1,f4.1 )        )         ! obs to stdv per channel

  ENDIF
  
!---------------------------------------------------------------------------
! Section 5c. Output to binary files with decoded FB-information
!---------------------------------------------------------------------------
    NRECF1 = NRECF1 + 1
    IF (IZCOUNT1 == MAX_PROF) THEN
       WRITE(6,*) ' ***Warning number of profiles exceeded MAX_PROF **'
       WRITE(6,*) ' ***stopped collecting data **'
       EXIT readloop
    ENDIF

! number of output records
    IZCOUNT1 = IZCOUNT1 + 1

    IF(ivarqc == 1 )THEN
! write only the data where WV-channel active in analysis
! if ih=1 write additionally hourly output files for later monitoring
       IF(ifsflag(1) < 100) THEN
          CALL WRITE_BIAS(UNIT=outunit,RADS=input_tovs)
          IF ( ih == 1 ) CALL WRITE_BIAS(UNIT=outunit_h,RADS=input_tovs)
       ENDIF
    ELSE
! write all data 
       CALL WRITE_BIAS(UNIT=outunit,RADS=input_tovs)
       IF ( ih == 1 ) CALL WRITE_BIAS(UNIT=outunit_h,RADS=input_tovs)
    ENDIF

!---------------------------------------------------------------------------
! Section 6. Read next message/record
!---------------------------------------------------------------------------
        LFIRST = .FALSE.
      ENDDO getdata
    ENDDO readloop

!---------------------------------------------------------------------------
! Section 7. File end, close FB file, print summary information
!---------------------------------------------------------------------------
    CALL PBCLOSE(IUNIT,IRET)
!   CALL SYSTEM(YDEL)

    WRITE (7,*) 'NUMBER OF RECORDS READ (INC HEADER)    ',NREC
    WRITE (7,*) 'NUMBER OF RECORDS SELECTED             ',NRECF1
    WRITE (7,*) 'TOTAL NUMBER OF RECORDS OUTPUT         ',IZCOUNT1
    WRITE (7,*) ' '
    WRITE (8,*) 'NUMBER OF RECORDS READ (INC HEADER)    ',NREC
    WRITE (8,*) 'NUMBER OF RECORDS SELECTED             ',NRECF2
    WRITE (8,*) 'TOTAL NUMBER OF RECORDS OUTPUT         ',IZCOUNT2
    WRITE (6,*) 'NUMBER OF RECORDS READ (INC HEADER)    ',NREC
    WRITE (6,*) 'NUMBER OF RECORDS SELECTED             ',NRECF1
    WRITE (6,*) 'TOTAL NUMBER OF RECORDS OUTPUT         ',IZCOUNT1
    WRITE (8,*) ' '
 
! some output on number of data in different categories
!--------------------------------------------------------
    PRINT *
    PRINT *,'number of flagged data for WV channel :'
    PRINT *,'icount_baddat',icount_baddat(1:numsats)
    PRINT *,'icount_used  ',icount_used(1:numsats)
    PRINT *,'icount_act   ',icount_act(1:numsats)
    PRINT *,'icount_var   ',icount_var(1:numsats)
    PRINT *,'icount_varrej',icount_varrej(1:numsats)
    PRINT *,'icount_rej   ',icount_rej(1:numsats)
    PRINT *,'icount_pass  ',icount_pass(1:numsats)
    PRINT *,'icount_fgrej ',icount_fgrej(1:numsats)
    PRINT *,'icount_verco ',icount_verco(1:numsats)
    PRINT *,'icount_rdbrej',icount_rdbrej(1:numsats)
    PRINT *,'icount_black ',icount_black(1:numsats)
!   ENDDO innerloop

!---------------------------------------------------------------------------
! Section 8. Section for monitoring application in bias_geos
!            Updating of history files if no data have been found
!---------------------------------------------------------------------------
! if no data are found add missing data line to history files and exit with error
! (date for lines taken from namelist input, supposing that one FB-file does not
!  contain data for more than a day)
!---------------------------------------------------------------------------------
  IF (IZCOUNT1 == 0) THEN
     WRITE(6,*) 'no data in FB-file, update history files with missing data line !'
     DO i=1,numsats
        itim=itim0
        jyear=iyear0
        jmon =imon0
        jday =iday0
        IF (IHOURLY(i) == 1) THEN 
           itim=itim0+2
           IF (itim >= 24) THEN
              jyear=iyearz
              jmon =imonz
              jday =idayz
              itim =00
           ENDIF
        ENDIF

        OPEN(UNIT=49+i,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
        DO iband=1,6
           WRITE(49+i,1001) jyear,jmon,jday,itim      ,&
                            irtype,sats(i),iband,-9999,-9999,0
        ENDDO
 1001   FORMAT(4i6,i3,i5,i3,i9,i9,i4)
        CLOSE(49+i)

        OPEN(UNIT=69+i,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
        DO iband=1,6
           WRITE(69+i,1001) jyear,jmon,jday,itim      ,&
                            irtype,sats(i),iband,-9999,-9999,0
        ENDDO
        CLOSE(69+i)

        OPEN(UNIT=79+i,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
        DO iband=1,6
           WRITE(79+i,1001) jyear,jmon,jday,itim      ,&
                            irtype,sats(i),iband,-9999,-9999,0
        ENDDO
        CLOSE(79+i)
! if necessary also hourly feedback files
        IF (IHOURLY(i) == 1) THEN
          OPEN(UNIT=89+i,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
          OPEN(UNIT=59+i,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
          itim=itim0
          jyear=iyear0
          jmon =imon0
          jday =iday0
          idate=jyear*1000000 + jmon*10000 + jday*100 + itim
          idatez=iyearz*1000000 + imonz*10000 + idayz*100 + itimz
          DO WHILE (idate <= idatez)
             DO iband=1,6
                WRITE(89+i,1001) jyear,jmon,jday,itim      ,&
                                 irtype,sats(i),iband,-9999,-9999,0
                WRITE(59+i,1001) jyear,jmon,jday,itim      ,&
                                 irtype,sats(i),iband,-9999,-9999,0
             ENDDO
             itim=itim+1
             IF (itim >= 24) THEN
                jyear=iyearz
                jmon =imonz
                jday =idayz
                itim =00
             ENDIF
             idate=jyear*1000000 + jmon*10000 + jday*100 + itim
          ENDDO
          CLOSE(89+i)
          CLOSE(59+i)
        ENDIF
     ENDDO
!    write error message to standard error file/standard output file
     WRITE(0,*) 'no output records, input data file empty ?! NREC/IZCOUNT1= ',&
                NREC,IZCOUNT1
  ENDIF

  STOP
  END

!---------------------------------------------------------------------------
! End of decoding program
!-----------------------------------------------------------------------

! Subroutine for setting pointers to the quality flag indicators in BUFR
!-----------------------------------------------------------------------  
      SUBROUTINE APP3V(LD4V,KVIND,RVIND &
                     ,KELEM,KVALS,KAPP,KBOX,KLEN,KBOXR,VALS &
                     ,KA3VFIFL,KA3VFGFL,KA3VDPFL,KA3VQCFL,KA3VBLFL &
                     ,KA3VDTEV,KA3VBLEV,KA3VSYDTEV,KA3VDTST &
                     ,KA3VHRFGDEP,KA3VFC1DEP,KA3VFC2DEP &
                     ,KA3VLRANDEP,KA3VHRANDEP,KA3VPGE &
                     ,KA3VFGER,KA3VOBER,KA3VPEER,KA3VFIER,KA3VREER &
                     ,LDFAIL)
      IMPLICIT LOGICAL (L)
      DIMENSION KBOXR(*),VALS(*)
      ROMF     =32.
      ROMA     =33.
      RSIMFC1  =1001.
      RSIMFC2  =1002.
      RSIMLAST =999.
      RUPDFIRST=1.
      RUPDLAST =9.
      IPGENAPP =3
      IPSTATCD =4
      IPUPDNO  =5
      IPSIMNO  =6
      IF(LD4V) THEN
        R3VFLAG =66.
        R3VEVENT=67.
        R3VDEPAR=65.
      ELSE
        R3VFLAG  =62.
        R3VEVENT =63.
        R3VDEPAR =61.
      ENDIF
      RFGER=32.
      ROBER=33.
      RPEER=34.
      RFIER=35.
      RREER=36.
      KA3VFIFL=KVIND               ! Final QC Flag
      KA3VFGFL=KVIND               ! Fg QC flag
      KA3VDPFL=KVIND               ! Departure flag
      KA3VQCFL=KVIND               ! VarQC flag
      KA3VBLFL=KVIND               ! Blacklist flag
      KA3VDTEV=KVIND               ! Datum event flags
      KA3VBLEV=KVIND               ! Blacklist event
      KA3VSYDTEV=KVIND             ! SYNOP datum status event
      KA3VDTST=KVIND               ! Datum status
      KA3VHRFGDEP=KVIND            ! High resolution FG departure  (Before Ts and Tstratosphere replaced)
      KA3VFC1DEP=KVIND             ! High resolution FG departure  (After ..)
      KA3VFC2DEP=KVIND             ! Low resolution Obs-FG
      KA3VLRANDEP=KVIND            ! Low resolution Obs-AN
      KA3VHRANDEP=KVIND            ! High resolution Obs-AN
      KA3VPGE=KVIND                ! Probability of Gross error (VarQC output)
      KA3VFGER=KVIND               ! FG error
      KA3VOBER=KVIND               ! Observation error
      KA3VPEER=KVIND               ! Persistance error
      KA3VFIER=KVIND               ! Final observation error
      KA3VREER=KVIND               ! Representativeness error
      DO ja=1,KAPP
        iboxr=KVIND
        IADD=(ja-1)*KLEN
        DO JE=KBOX,1,-1
          IF(KBOXR(JE+IADD).NE.KVIND  .AND. &
            KBOXR(JE+IADD).NE.     0 .AND.  &
            KBOXR(JE+IADD).NE.222000 .AND. &
            KBOXR(JE+IADD).NE.  1031 .AND. &
            KBOXR(JE+IADD).NE.  1032 .AND. &
            KBOXR(JE+IADD).NE.  1201 .AND. &
            KBOXR(JE+IADD).NE.  8024 .AND. &
            KBOXR(JE+IADD).NE. 33210 .AND. &
            KBOXR(JE+IADD).NE. 33211      ) THEN
            iboxr=KBOXR(JE+IADD)
            iboxr1=KBOXR(JE)
            GOTO 222
          ENDIF
        ENDDO
 222    continue

        IF(VALS(IPGENAPP+IADD).EQ.R3VFLAG) THEN
          IF(IBOXR.EQ.33209) KA3VFIFL=ja
          IF(IBOXR.EQ.33208) KA3VFGFL=ja
          IF(IBOXR.EQ.33207) KA3VDPFL=ja
          IF(IBOXR.EQ.33206) KA3VQCFL=ja
          IF(IBOXR.EQ.33205) KA3VBLFL=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VEVENT) THEN
          IF(IBOXR.EQ.33236) KA3VDTEV=ja
          IF(IBOXR.EQ.33249) KA3VBLEV=ja
          IF(IBOXR.EQ.33237) KA3VSYDTEV=ja
          IF(IBOXR.EQ.33234) KA3VDTST=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
              IBOXR.EQ.33250) THEN
          KA3VPGE=ja
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
              IBOXR.EQ.IBOXR1.AND.KBOXR(4+IADD).EQ.008023) THEN
          IF(VALS(IPSTATCD+IADD).EQ.RFGER) THEN
            KA3VFGER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.ROBER) THEN
            KA3VOBER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RPEER) THEN
            KA3VPEER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RFIER) THEN
            KA3VFIER=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.RREER) THEN
            KA3VREER=ja
!-- Special case for Paddies... RFGER etc not given!
          ELSE
            KA3VFGER=ja
            KA3VREER=ja-1
            KA3VPEER=ja-2
            KA3VOBER=ja-3
            KA3VFIER=ja-4
          ENDIF
        ELSEIF(VALS(IPGENAPP+IADD).EQ.R3VDEPAR .AND. &
              IBOXR.EQ.IBOXR1.AND.KBOXR(4+IADD).EQ.008024) THEN
          IF(VALS(IPSTATCD+IADD).EQ.ROMF) THEN
            KA3VHRFGDEP=ja
          ELSEIF(VALS(IPSTATCD+IADD).EQ.ROMA) THEN
            IF(VALS(IPUPDNO+IADD).EQ.RUPDFIRST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC1) KA3VFC1DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC2) KA3VFC2DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RUPDLAST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VHRANDEP=ja
            ELSE
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ENDIF
!-- Special case for Paddies... ROMA and ROMF not given!
          ELSE
            IF(VALS(IPUPDNO+IADD).EQ.RUPDFIRST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC1) KA3VFC1DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMFC2) KA3VFC2DEP=ja
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RUPDLAST) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VHRANDEP=ja
            ELSEIF(VALS(IPUPDNO+IADD).EQ.RVIND) THEN
              IF(VALS(IPSIMNO+IADD).EQ.RVIND) KA3VHRFGDEP=ja
            ELSE
              IF(VALS(IPSIMNO+IADD).EQ.RSIMLAST) KA3VLRANDEP=ja
            ENDIF
          ENDIF
        ENDIF
      ENDDO
!
      LDFAIL=KA3VFIFL   .EQ.KVIND .OR. &
            KA3VFGFL   .EQ.KVIND .OR. &
            KA3VDPFL   .EQ.KVIND .OR. &
            KA3VQCFL   .EQ.KVIND .OR. &
            KA3VBLFL   .EQ.KVIND .OR. &
            KA3VDTEV   .EQ.KVIND .OR. &
            KA3VBLEV   .EQ.KVIND .OR. &
            KA3VDTST   .EQ.KVIND .OR. &
            KA3VHRFGDEP.EQ.KVIND .OR. &
            KA3VFC1DEP .EQ.KVIND .OR. &
            KA3VFC2DEP .EQ.KVIND .OR. &
            KA3VLRANDEP.EQ.KVIND .OR. &
            KA3VHRANDEP.EQ.KVIND .OR. &
            KA3VPGE    .EQ.KVIND .OR. &
            KA3VFGER   .EQ.KVIND .OR. &
            KA3VOBER   .EQ.KVIND .OR. &
            KA3VPEER   .EQ.KVIND .OR. &
            KA3VFIER   .EQ.KVIND .OR. &
            KA3VREER   .EQ.KVIND
!
      RETURN
      END
      SUBROUTINE STID(NMDI,KBOBTYP,KBCDTYP,IPWMOBN,IPSTID &
                    ,KVALS,PVALUES,CDVALS,CDSTID,KOBTYPE)
      REAL PVALUES(KVALS)
      INTEGER NOUT
      CHARACTER*8  CDSTID,CLBLANK,CLSTID1,CLSTID2
      CHARACTER*80 CDVALS(KVALS)
!
      NOUT=6
      RMDB    = 1.7E38
      EPSBUFR = 1.E-10
      RUPMLIM = RMDB+EPSBUFR
      RDWMLIM = RMDB-EPSBUFR
!
!*          1.1    LAND SURFACE
!
      NBOTLSUR   =   0
      NBLSST     =   6
!
!*          1.1.1  SYNOP (NORMAL)
!
      NBLSSTSY   =   1
!
!*          1.1.2  SYNOP (HIGH LEVEL) ; INVENTED
!
      NBLSSTH1   =   2
!
!*          1.1.3  ABBREVIATED SYNOP (NORMAL)
!
      NBLSSTSA   =   9
!
!*          1.1.4  ABBREVIATED SYNOP (HIGH LEVEL) ; INVENTED
!
      NBLSSTH2   =  10
!
!*          1.1.5  AUTOMATIC LAND SYNOP (NORMAL)
!
      NBLSSTAS   =   3
!
!*          1.1.6  AUTOMATIC LAND SYNOP (HIGH LEVEL) ; INVENTED
!
      NBLSSTH3   =   4
!
!*          1.2    SEA SURFACE
!
      NBOTSSUR   =   1
      NBSSST     =   7
!
!*          1.2.1  DRIBU 1
!
      NBSSSTD1   =  21
!
!*          1.2.2  AUTOMATIC SHIP
!
      NBSSSTAS   =  13
!
!*          1.2.3  REDUCED SHIP
!
      NBSSSTRS   =  19
!
!*          1.2.4  SHIP 1
!
      NBSSSTS1   =  11
!
!*          1.2.5  SHIP 2
!
      NBSSSTS2   =   9
!
!*          1.2.6  DRIBU 2 (BATHY)
!
      NBSSSTD2   =  22
!
!*          1.2.7  DRIBU 3 (TESAC)
!
      NBSSSTD3   =  23
!
!*          1.3    UPPER AIR SOUNDINGS
!
      NBOTUPAS   =   2
      NBUAST     =   7
!
!*          1.3.1  PILOT
!
      NBUSSTPI   =  91
!
!*          1.3.2  PILOT SHIP
!
      NBUSSTPS   =  92
!
!*          1.3.3  WIND PROFILERS
!
      NBUSSTWP   =  95
!
!*          1.3.4  TEMP SHIP
!
      NBUSSTTS   = 102
!
!*          1.3.5  TEMP DROP SONDE
!
      NBUSSTTD   = 103
!
!*          1.3.6  MOBILE TEMP
!
      NBUSSTTM   = 106
!
!*          1.3.7  TEMP
!
      NBUSSTTE   = 101
!
!*          1.4    SATELLITE SOUNDINGS
!
      NBOTSATS   =   3
      NBSMST     =  11
!
!*          1.4.1  HIGH RESOLUTION TOVS
!
      NBSSTHT1   =   0
      NBSSTHT2   =  51
!
!*          1.4.2  PAOB
!
      NBSSTPAO   = 161
!
!*          1.4.3  SATEM, LOW LEVEL TEMPERATURES
!
      NBSSTSLT   =  61
!
!*          1.4.4  SATEM, PWC
!
      NBSSTSPW   =  62
!
!*          1.4.5  SATEM, HIGH LEVEL TEMPERATURES
!
      NBSSTSHT   =  63
!
!*          1.4.6  MERGED SATEM
!
      NBSSTSME   =  65
!
!*          1.4.7  250KM TOVS, LOW LEVEL TEMPERATURES
!
      NBSSTTLT   =  71
!
!*          1.4.8  250KM TOVS, PWC
!
      NBSSTTPW   =  72
!
!*          1.4.9  250KM TOVS, HIGH LEVEL TEMPERATURES
!
      NBSSTTHT   =  73
!
!*          1.4.10 MERGED 250KM TOVS
!
      NBSSTTME   =  75
!
!*          1.5    AIREPS
!
      NBOTAIRE   =   4
      NBAIST     =   4
!
!*          1.5.1  AIREP
!
      NBAISTAI   = 142
!
!*          1.5.2  COLBA
!
      NBAISTCO   = 143
!
!*          1.5.3  AMDAR
!
      NBAISTAM   = 144
!
!*          1.5.4  ACARS
!
      NBAISTAC   = 145
!
!*          1.6    SATOBS
!
      NBOTSATO   =   5
      NBSAST     =   4
!
!*          1.6.1  TEMPERATURE+WIND SATOBS
!
      NBSOSTTW   =  82
!
!*          1.6.2  WIND ONLY SATOBS
!
      NBSOSTWO   =  83
!
!*          1.6.3  TEMPERATURE ONLY SATOB 1
!
      NBSOSTT1   =  84
!
!*          1.6.4  TEMPERATURE ONLY SATOB 2
!
      NBSOSTT2   =  85
!
!*          1.7    ERS-1
!
      NBOTERS1   =  12
      NBERST     =   2
      NBSSMI     =  127
!
!*          1.7.1  ERS-1
!
      NBERST01   =   8
!
!*          1.7.2  ERS-1
!
      NBERST02   = 122
!
!*          1.8    PAOB
!
      NBOTPAOB   =  253
      NBPAST     =    1
!
!*          1.8.1  PAOB
!
      NBPAST01   = 164
!
!*          2.3         STATION ID
!
      ISTWBL= ipwmobn
      ISTID = ipstid
      CDSTID = '        '
      KOBTYPE=99
!
!*          2.3.1       LAND SURFACE OBS.
!
      IF(KBOBTYP.EQ.NBOTLSUR)                      THEN
         KOBTYPE=1
         IF(ISTID .NE.NMDI.AND. &
           ISTWBL.NE.NMDI     )                      THEN
            IBL    = NINT(PVALUES(ISTWBL))
            IST    = NINT(PVALUES(ISTID ))
            KSTID  = IBL*1000 + IST
            WRITE(CDSTID,'(3X,I5.5)') KSTID
         ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED FOR LAND SURFACE OBS.'')')
            STOP 'endrun'
         ENDIF
      ENDIF
!
!*          2.3.2       SEA SURFACE OBS.
!
      IF(KBOBTYP.EQ.NBOTSSUR)                      THEN
!
!*          2.3.2.1     DRIBUS
!
         IF(KBCDTYP.EQ.NBSSSTD1)                      THEN
            KOBTYPE=4
            IF(ISTID.NE.NMDI)                            THEN
               IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                       PVALUES(ISTID).LE.RUPMLIM     )) THEN
                  KSTID=NINT(PVALUES(ISTID))
                  WRITE(CDSTID,'(3X,I5.5)') KSTID
               ENDIF
            ENDIF
!
!*          2.3.2.2     SHIPS
!
         ELSE
            KOBTYPE=1
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN=MOD(ICHAR,1000)
               IPOS=ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.3       UPPERAIR SOUNDINGS
!
      IF(KBOBTYP.EQ.NBOTUPAS)                  THEN  
!
!*          2.3.3.1     LAND PILOT
!
         IF(KBCDTYP.EQ.NBUSSTPI)                  THEN  
            KOBTYPE=6
            IF(ISTID .NE.NMDI.AND. &
              ISTWBL.NE.NMDI     )                      THEN
               IBL    = NINT(PVALUES(ISTWBL))
               IST    = NINT(PVALUES(ISTID ))
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
               WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED FOR LAND PILOT OBS.'')')
               STOP 'endrun'
            ENDIF
!
!*          2.3.3.2     SHIP PILOT
!
         ELSE IF(KBCDTYP.EQ.NBUSSTPS)             THEN  
            KOBTYPE=6
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
!
!*          2.3.3.3     WIND PROFILER
!
         ELSE IF(KBCDTYP.EQ.NBUSSTWP)             THEN  
            KOBTYPE=6
            IF(ISTID .NE.NMDI.AND. &
              ISTWBL.NE.NMDI     )                      THEN
               IBL    = NINT(PVALUES(ISTWBL))
               IST    = NINT(PVALUES(ISTID ))
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
               WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED  FOR WIND PROFILER OBS.'')')
               STOP 'endrun'
            ENDIF
!
!*          2.3.3.4     LAND TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTE)             THEN  
            KOBTYPE=5
            IF(ISTID .NE.NMDI.AND. & 
              ISTWBL.NE.NMDI     )                      THEN
               IBL    = NINT(PVALUES(ISTWBL))
               IST    = NINT(PVALUES(ISTID ))
               KSTID  = IBL*1000 + IST
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ELSE
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
               WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED  FOR LAND TEMP OBS.'')')
               STOP 'endrun'
            ENDIF
!
!*          2.3.3.5     SHIP TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTS)             THEN  
            KOBTYPE=5
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
!
!*          2.3.3.6     DROP TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTD)             THEN  
            KOBTYPE=5
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
!
!*          2.3.3.7     MOBILE TEMP
!
         ELSE IF(KBCDTYP.EQ.NBUSSTTM)             THEN  
            KOBTYPE=5
            IF(ISTID.NE.NMDI)                            THEN
               ICHAR=NINT(PVALUES(ISTID))
               ILEN =MOD(ICHAR,1000)
               IPOS =ICHAR/1000
!
               IBL=INDEX(CDVALS(ISTID)(1:ILEN),' ')
               IF(IBL.GT.1.AND.IBL.LE.8) THEN
                  CLBLANK= '        '
                  ILN1   = 9-IBL
                  ILN2   = IBL-1
                  CDSTID = CLBLANK(1:ILN1) // CDVALS(ISTID)(1:ILN2)
                  KSTID  = 0
               ELSE
                  CDSTID = CDVALS(ISTID)(1:8)
                  KSTID  = 0
               ENDIF
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.6       AIREP
!
      IF(KBOBTYP.EQ.NBOTAIRE)                  THEN  
         KOBTYPE=2
         IF(ISTID.NE.NMDI)                        THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               ICHAR = NINT(PVALUES(ISTID))
               ILEN  = MOD(ICHAR,1000)
               IPOS  = ICHAR/1000
!
               CLBLANK='        '
               IF(ILEN.LT.8)                                THEN
                  ILM=8-ILEN
                  CLSTID1=CLBLANK(1:ILM) // CDVALS(ISTID)(1:ILEN)
               ELSE
                  CLSTID1=CDVALS(ISTID)(1:8)
               ENDIF
!
               IBL=INDEX(CLSTID1,' ')
               IF(IBL.GT.1.AND.IBL.LE.8)                 THEN
                  ILN1=9-IBL
                  ILN2=IBL-1
                  CLSTID2=CLBLANK(1:ILN1) // CLSTID1(1:ILN2)
               ELSE
                  CLSTID2=CLSTID1
               ENDIF
               CDSTID = CLSTID2
               KSTID  = 0
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.7       SATOB
!
      IF(KBOBTYP.EQ.NBOTSATO)                      THEN  
         KOBTYPE=3
         IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               KSTID=NINT(PVALUES(ISTID))
               WRITE(CDSTID,'(5X,I3.3)') KSTID
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.9       PAOB
!
      IF(KBOBTYP.EQ.NBOTPAOB)                      THEN  
         KOBTYPE=8
         KSTID  = 0
         CDSTID = '    PAOB'
      ENDIF
!
!*          2.3.10      SCATERROMETER
!
      IF(KBOBTYP.EQ.NBOTERS1)                      THEN
         IF(KBCDTYP.EQ.NBSSMI) THEN
           KOBTYPE=7
         ELSE
           KOBTYPE=9
         ENDIF
         IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               KSTID=NINT(PVALUES(ISTID))
               WRITE(CDSTID,'(3X,I5.5)') KSTID
            ENDIF
         ENDIF
      ENDIF
!
!*          2.3.11      SATELLITE SOUNDING
!
      IF(KBOBTYP.EQ.NBOTSATS)                      THEN
         KOBTYPE=7
         IF(ISTID.NE.NMDI)                            THEN
            IF(.NOT.(PVALUES(ISTID).GE.RDWMLIM.AND. &
                    PVALUES(ISTID).LE.RUPMLIM     )) THEN
               KSTID=NINT(PVALUES(ISTID))
               WRITE(CDSTID,'(I8)') KSTID
            ENDIF
!
!*          2.3.11.1    ABORT IT
!
         ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETREPP'')')
            WRITE(NOUT,'('' STATION ID POSITION NOT DEFINED FOR SATELLITE SOUNDING OBS.'')')
            STOP 'endrun'
         ENDIF
      ENDIF
!
      RETURN
      END
