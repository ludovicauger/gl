  MODULE DECO_BUFR_1C

  USE MOD_RAD_BIAS_1C

  CONTAINS

    FUNCTION UNBUFR_BIAS(rad_start,rad_end,      &
                         bias_start,bias_end,    &
                         dev_start,dev_end,      &
                         an_dev_start,an_dev_end,&
                         pland,ptskin,pt2m,vals)

    IMPLICIT NONE

    TYPE(BIAS) :: UNBUFR_BIAS

    INTEGER, INTENT(IN) :: rad_start,rad_end,bias_start,bias_end,dev_start,dev_end
    INTEGER, INTENT(IN) :: pland,ptskin,pt2m,an_dev_start,an_dev_end

    REAL, INTENT(IN) :: vals(:)

    unbufr_bias%n_header = end_header - start_header + 1
    unbufr_bias%header(1)= vals(7+6)
    unbufr_bias%header(2)= vals(16+6)
    unbufr_bias%header(3)= vals(17+6)
    unbufr_bias%header(4)= vals(18+6)
    unbufr_bias%header(5)= vals(19+6)
    unbufr_bias%header(6)= vals(20+6)
    unbufr_bias%header(7)= vals(21+6)
    unbufr_bias%header(8)= vals(22+6)
    unbufr_bias%header(9)= vals(23+6)
    unbufr_bias%header(13)= vals(12+6)
    if(NINT(vals(pland)) == 1)unbufr_bias%header(20)= 0
    if(NINT(vals(pland)) == 0)unbufr_bias%header(20)= 1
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
!    print * ,'bias_start:bias_end ',bias_start,bias_end
!    print * , vals(bias_start:bias_end)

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

    unbufr_bias%sensor     =vals(8+6) 
    unbufr_bias%dvar1_error = 0

    RETURN
    END FUNCTION UNBUFR_BIAS

  END MODULE DECO_BUFR_1C

!--------------------------------------------------------------------------

  PROGRAM BIASPREP

  USE DECO_BUFR_1C
  USE PARKIND1  ,ONLY : JPRB

  IMPLICIT NONE

! ACCUMULATE STATS FROM FEEDBACK FILES FOR BIAS CORRECTION PROGS
!--------------------------------------------------------------------------

! IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)

  INTEGER, PARAMETER :: JSUP=9, JSEC0=3, JSEC1=40, JSEC2=4096, JSEC3=4, JSEC4=2, &
                        JELEM=160000,   JBUFL=100000, &
                        JBPW=32,    &
                        JWORK=4096000, JBYTE=80000

  INTEGER, PARAMETER :: MAX_PROF=1500000
  INTEGER, PARAMETER :: KELEM=20000
  INTEGER, PARAMETER :: KVALS=360000



  INTEGER :: KBUFF(JBUFL)
  INTEGER :: KSUP(JSUP), KSEC0(JSEC0), KSEC1(JSEC1)
  INTEGER :: KSEC2(JSEC2), KSEC3(JSEC3), KSEC4(JSEC4)
  INTEGER :: KTDLST(KELEM), KTDEXP(KELEM)
  INTEGER :: KBOXR(JWORK)
  INTEGER :: IROWBT(54), kbox11
  
  REAL*8 ::  VALS64(KVALS)
  REAL*8 :: VALUES64(KVALS)

  REAL ::  VALS(KVALS)
  REAL :: VALUES(KVALS)
  REAL(KIND=JPRB) :: rdatastream

  CHARACTER(LEN=64)  :: CNAMES(KELEM), CBOXN(JELEM)
  CHARACTER(LEN=24)  :: CUNITS(KELEM), CBOXU(JELEM)
  CHARACTER(LEN=80)  :: CVALS(KVALS)
  INTEGER             :: OUTUNIT,outunit_h,ih,iband

! ---------------------------------------------------------------------------

  INTEGER :: IERR,   FAIL1(50), FAIL2(50)
  INTEGER :: IDYMON(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  INTEGER :: JYEAR, JMON, JDAY, ILFN
  INTEGER :: I1DVAR1, I1DVAR1_CL, I1DVAR1_Ns, I1DVAR1_CLD
  INTEGER :: I1DVAR2, I1DVAR2_CL, I1DVAR2_Ns, I1DVAR2_CLD
  INTEGER :: I3DVAR1, I3DVAR2
  INTEGER :: ITIM, IRET,  IUNIT, ICODE, IST, IEND, IK
  INTEGER :: IROW, ICOL, ICOL1, IIST1, IIST3, IIEND1, IIEND3
  INTEGER :: ICOLST(5), icol_4dstart
  INTEGER :: KERR, KPMISS, KPRUS, KBUFL, KEL, KTDLEN, KTDEXL
  INTEGER :: KBOX, KAPP, KLEN, KN
  INTEGER :: NRECF1, NRECF2, NREC
  INTEGER :: je
  INTEGER :: bias_off = 163
  INTEGER :: obs_rad  = 182
  INTEGER :: obs_bias  = 616
  INTEGER :: obs_dev   = 641
  INTEGER :: an_obs_dev   = 641
  INTEGER :: obs_chan  = 20 
  INTEGER :: pland     = 163 
  INTEGER :: ptskin     = 165
  INTEGER :: pt2m      = 168

  CHARACTER(LEN=80) :: YPFTABB
! CHARACTER(LEN=80) :: YPARMS, YPFTABB, YDEL
! CHARACTER(LEN=8)  :: YTABB
! CHARACTER(LEN=2)  :: YTIM(4) = (/'00','06','12','18'/)

  TYPE(BIAS) :: input_tovs

  REAL ::  MCLON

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
  REAL    :: RVIND = 1.7E38
  REAL    :: LWP
  LOGICAL :: lfirst = .TRUE.
  LOGICAL :: found_3d , found_4d
  LOGICAL ::    LL4DVAR
  LOGICAL :: LLMISSING,LLBLACKLISTED,LLRDBREJ,LLREDUNDANT,LLPASSIVE,LL3VCHDONE &
               ,LLREJECTED,LLVERCO,LLFGREJECTED,LLUSED,LLACTIVE,LLVARQC_NOT_FLAGGED,LLVARQC_FLAGGED

  INTEGER ::    IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
               ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST &
               ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP &
               ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE &
               ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL &
               ,IANRSTF,IANDSTF,I3VDTEV,IANREV,IFGQCFL,IANQCFL,IPANREV,IPANRSTF

  INTEGER  :: icount_bl = 0
  INTEGER  :: icount_act = 0
  INTEGER  :: icount_used = 0
  INTEGER  :: ifsflag(max_channels),obs_date,obs_time,ISAT,irtype
!---------------------------------------------------------------------------
! NAMELIST INPUT

! namelist input including iprepan, iesuite for fetching FB file from ECFS
! INTEGER ::  IVARQC, IMCIDAS, IESUITE, IPREPAN, &              ! Namelist 
!            IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &  ! Variables
!              JX,JTIM,ITIM0
! CHARACTER(LEN=4) :: CEXPT
! NAMELIST /INPUTS/ IVARQC, IMCIDAS, IESUITE, IPREPAN, CEXPT, &
!                   IYEAR0, IMON0, IDAY0, IYEARZ, IMONZ, IDAYZ, IDYINC, &
!                     RTOVS,JTIM,ITIM0,SATS,IRTYPES,LL4dvar

  LOGICAL :: RTOVS = .FALSE.

  CHARACTER(LEN=25 ) :: CBODY(20)                         
  CHARACTER(LEN=35 ) :: CHEAD                         
  INTEGER :: SATS(10),IRTYPES(10),IHOURLY(10),I,IFLG
  INTEGER ::  IVARQC, IMCIDAS, NUMSATS,                           & ! Namelist
              IYEAR0, IMON0, IDAY0, ITIM0,                        & ! start date
              IYEARZ, IMONZ, IDAYZ, ITIMZ, IDYINC,                & ! end date
              JX,IDS
  INTEGER :: SELECT_DATASTREAM

  NAMELIST /INPUTS/ IVARQC, IMCIDAS, NUMSATS,                &
                    IYEAR0, IMON0, IDAY0, ITIM0, IHOURLY,    &
                    IYEARZ, IMONZ, IDAYZ, ITIMZ, IDYINC,     &
                    RTOVS,SATS,IRTYPES,LL4dvar,YPFTABB,      &
		            SELECT_DATASTREAM

! External functions
  REAL(KIND=JPRB) :: datastream
!---------------------------------------------------------------------------
! BEGIN MAIN PROGRAM
CHEAD   ='DAY TIME IDN SCAN SEN SKIN LAT LON '
CBODY(1)='CH01 FI01 RD01 DI01 BI01 '
CBODY(2)='CH02 FI02 RD02 DI02 BI02 '  
CBODY(3)='CH03 FI03 RD03 DI03 BI03 '
CBODY(4)='CH04 FI04 RD04 DI04 BI04 '
CBODY(5)='CH05 FI05 RD05 DI05 BI05 '
CBODY(6)='CH06 FI06 RD06 DI06 BI06 '
CBODY(7)='CH07 FI07 RD07 DI07 BI07 '
CBODY(8)='CH08 FI08 RD08 DI08 BI08 '
CBODY(9)='CH09 FI09 RD09 DI09 BI09 '
CBODY(10)='CH10 FI10 RD10 DI10 BI10 '
CBODY(11)='CH11 FI11 RD11 DI11 BI11 '
CBODY(12)='CH12 FI12 RD12 DI12 BI12 '
CBODY(13)='CH13 FI13 RD13 DI13 BI13 '
CBODY(14)='CH14 FI14 RD14 DI14 BI14 '
CBODY(15)='CH15 FI15 RD15 DI15 BI15 '
CBODY(16)='CH16 FI16 RD16 DI16 BI16 '
CBODY(17)='CH17 FI17 RD17 DI17 BI17 '
CBODY(18)='CH18 FI18 RD18 DI18 BI18 '
CBODY(19)='CH19 FI19 RD19 DI19 BI19 '
CBODY(20)='CH20 FI20 RD20 DI20 BI20 '

! read namelist input
!---------------------------------------------------------------------------
  LL4DVAR=.true.      
  READ(5,INPUTS,END=100)
  100  CONTINUE
  print * ,' namelist inputs'
  WRITE(6,INPUTS  )
  print * ,' '

! OPEN OUTPUT FILES

  DO i=1,numsats
   CALL OPEN_BIAS(UNIT=30+(i-1),MODE='NEW')
  ENDDO

  OPEN(UNIT=7,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=8,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=9,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=10,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=11,STATUS='UNKNOWN',POSITION='APPEND')
  OPEN(UNIT=12,STATUS='UNKNOWN',POSITION='APPEND')

!---------------------------------------------------------------------------
  IF ( IMCIDAS == 1 ) THEN

     OPEN(UNIT=2050,FILE='txt_hirs_15')
     OPEN(UNIT=2060,FILE='txt_hirs_14')
     OPEN(UNIT=2070,FILE='txt_hirs_16')
     OPEN(UNIT=2080,FILE='txt_hirs_17')
     OPEN(UNIT=2061,FILE='txt_msu')
     OPEN(UNIT=2062,FILE='txt_ssu')
     OPEN(UNIT=2053,FILE='txt_amsua_15')
     OPEN(UNIT=2073,FILE='txt_amsua_16')
     OPEN(UNIT=2083,FILE='txt_amsua_17')
     OPEN(UNIT=2223,FILE='txt_amsua_20')
     OPEN(UNIT=2074,FILE='txt_amsub_16')
     OPEN(UNIT=2084,FILE='txt_amsub_17')
     OPEN(UNIT=2466,FILE='txt_ssmi_13')
     OPEN(UNIT=2476,FILE='txt_ssmi_14')
     OPEN(UNIT=2486,FILE='txt_ssmi_15')
     write(2050,'((a35),(20a25))')CHEAD,CBODY
     write(2060,'((a35),(20a25))')CHEAD,CBODY
     write(2070,'((a35),(20a25))')CHEAD,CBODY
     write(2080,'((a35),(20a25))')CHEAD,CBODY
     write(2061,'((a35),(20a25))')CHEAD,CBODY
     write(2062,'((a35),(20a25))')CHEAD,CBODY
     write(2053,'((a35),(20a25))')CHEAD,CBODY
     write(2073,'((a35),(20a25))')CHEAD,CBODY
     write(2083,'((a35),(20a25))')CHEAD,CBODY
     write(2223,'((a35),(20a25))')CHEAD,CBODY
     write(2074,'((a35),(20a25))')CHEAD,CBODY
     write(2084,'((a35),(20a25))')CHEAD,CBODY
     write(2466,'((a35),(20a25))')CHEAD,CBODY
     write(2476,'((a35),(20a25))')CHEAD,CBODY
     write(2486,'((a35),(20a25))')CHEAD,CBODY

     WRITE (7,201) IYEAR0,IMON0,IDAY0,IYEARZ,IMONZ,IDAYZ,IDYINC
     WRITE (8,201) IYEAR0,IMON0,IDAY0,IYEARZ,IMONZ,IDAYZ,IDYINC
     201 FORMAT (/1X,' START  YEAR MONTH   DAY   END  YEAR MONTH   DAY', &
                 '  DAY INCREMENT'/1X,5X,3I6,6X,3I6,6X,I6)
  ENDIF

! JYEAR = IYEAR0
! JMON = IMON0
! JDAY = IDAY0
! ILFN = JYEAR*10000 + JMON*100 + JDAY
! WRITE (7,*) 'START DATE         ',ILFN
! WRITE (8,*) 'START DATE         ',ILFN


!   if(itim0 == 0)jtim=1
!   if(itim0 ==  6)jtim=2
!   if(itim0 == 12)jtim=3
!   if(itim0 == 18)jtim=4

!     ITIM=JTIM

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
!     GET FEEDBACK FILES
!     WRITE (YTABB,'(i8)') ILFN
!     YPFTABB = 'prss'//YTABB//YTIM(ITIM)

! IF (IPREPAN == 0 .AND. IESUITE == 0 ) CEXPT='0001'    ! OPS
! IF (IPREPAN == 0 .AND. IESUITE == 1 ) CEXPT='0011'    ! OPS
! IF (IPREPAN == 0 .AND. IESUITE == 2 ) CEXPT='0012'    ! OPS
! IF (IPREPAN == 0 .AND. IESUITE == 3 ) CEXPT='0013'    ! OPS

! IF (IPREPAN /= 1) THEN       ! OPS or esuite
!   YPARMS = 'ENV=$HOME/.kshrc ksh ecp  ec:/emos/an/'//CEXPT//'/'&    !  ws
!   YPARMS = '$ECFS_SYS_PATH/ecp.p -n   ec:/emos/an/'//CEXPT//'/'&    ! vpp  .........
!    //YTABB(1:6)//'/'//YTABB(7:8)//YTIM(ITIM)//'/fbrad1c '//YPFTABB
! ELSE
!   YPARMS = 'ENV=$HOME/.kshrc ksh ecp ec:/prepan/'//CEXPT//'/' &   ! prepan
!               //YTABB//YTIM(ITIM)//'/fbrad1c '//YPFTABB

! ENDIF
 
!     YDEL = 'rm '//YPFTABB
!     PRINT * ,' ECFILE IN    ',YPARMS
!     CALL SYSTEM(YPARMS)
!     PRINT * ,' ECFILE PARMS ',YPARMS

!---------------------------------------------------------------------------
!     OPEN FILE CONTAINING BUFR DATA.
      IRET = 0
      PRINT * ,' OPENING FILE ',YPFTABB
      CALL PBOPEN(IUNIT,YPFTABB,'r',IRET)
      IF (IRET == -1) PRINT *,'open failed'
      IF (IRET == -2) PRINT *,'Invalid file name'
      IF (IRET == -3) PRINT *,'Invalid open mode specified'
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
!---------------------------------------------------------------------------
!     READ BUFR MESSAGE.
      NRECF1 = 0
      NRECF2 = 0
      NREC = 0

 300  CONTINUE


readloop:&
        DO
          NREC = NREC+1
          IERR = 0
          KBUFL = 0
          IRET = 0
          CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
          IF (IRET == -1) THEN
            PRINT *,'NUMBER OF SUBSETS     ',iobs
            PRINT *,'NUMBER OF MESSAGES    ',n
            EXIT readloop
          ENDIF
          IF (IRET == -2) STOP 'File handling problem'
          IF (IRET == -3) STOP 'Array too small for product'
  
          N = N+1
          KBUFL = KBUFL/nbytpw + 1
          IF (N < NR) CYCLE readloop
!---------------------------------------------------------------------------
!         EXPAND BUFR MESSAGE.
   400    CONTINUE
  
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

          iobs = iobs + ksec3(3)
          npack = npack + 1
!---------------------------------------------------------------------------
!         FIRST GET DATA DESCRIPTORS
  
!         CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
!         IF (KERR /= 0) CALL EXIT(2)
          CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
          IF (KERR /= 0) CALL EXIT(2)
 if(nrec == 1     )then
         print * ,' bufrx  ',KEL
         do  IROW = 1,KEL 
         print '(i6,f10.3,i12)',irow,values64(irow),ktdexp(irow)
          enddo 
       endif
!---------------------------------------------------------------------------
!         4.6 PRINT SECTION 4 (DATA).
   
          IST = 1
          IEND =ksec3(3)               

          ICODE = 0                                   ! Print data
  
          VALUES(1:KTDEXL*KSEC3(3))=VALUES64(1:KTDEXL*KSEC3(3))
getdata:&
          DO IK=IST, IEND
  
            IERR=0
            CALL BUBOX(IK,KSUP,KEL,KTDEXP,CNAMES,CUNITS,KVALS,VALUES64, &
                       KBOX,KAPP,KLEN,KBOXR,VALS64,CBOXN,CBOXU,IERR)
            IF(IERR /= 0) then
               print*,'bubox error:',IERR
               CALL EXIT(2)
            END IF

            DO JE=1,KTDEXL
               IF(KTDEXP(JE).EQ.033220) IPANREV=JE
               IF(KTDEXP(JE).EQ.033233) IPANRSTF=JE
            ENDDO

            VALS(1:KLEN*KAPP)=VALS64(1:KLEN*KAPP)
        
! get q/c pointers 


       CALL APP3V(LL4DVAR,NVIND,RVIND &
               ,JELEM,KVALS,KAPP,KBOX,KLEN,KBOXR,VALS &
               ,IA3VFIFL,IA3VFGFL,IA3VDPFL,IA3VQCFL,IA3VBLFL &
               ,IA3VDTEV,IA3VBLEV,IA3VSYDTEV,IA3VDTST &
               ,IA3VHRFGDEP,IA3VFC1DEP,IA3VFC2DEP &
               ,IA3VLRANDEP,IA3VHRANDEP,IA3VPGE &
               ,IA3VFGER,IA3VOBER,IA3VPEER,IA3VFIER,IA3VREER,LLFAIL)

      IF(LLFAIL.ne.0) THEN
 
        WRITE(6,'(1X,A,3I6,1X,A8,2F8.2)') &
          ' No feedback in report number: ',IOBS,IERR 
      ENDIF
  

            isat=vals(13)
            iflg = 0
!  delete unwanted sats

  DO i = 1,10
   IF( isat == sats(i) ) iflg=1
  ENDDO  
     if(iflg == 0 )cycle

  rdatastream = datastream(REAL(ksec1(6),KIND=JPRB),REAL(ksec1(7),KIND=JPRB), &
   &            REAL(vals(8),KIND=JPRB),REAL(vals(9),KIND=JPRB),            &
   &            REAL(vals(13),KIND=JPRB))
  if ( NINT(rdatastream) /= select_datastream ) cycle getdata

  irtype=vals(14)
  if(irtype < 0 .or. irtype > 11 ) cycle
  IF( IRTYPE == 0 ) OBS_CHAN=20
  IF( IRTYPE == 1 ) OBS_CHAN=4
  IF( IRTYPE == 2 ) OBS_CHAN=3 
  IF( IRTYPE == 3 ) OBS_CHAN=15
  IF( IRTYPE == 4 ) OBS_CHAN=5
  IF( IRTYPE == 6 ) OBS_CHAN=7
  IF( IRTYPE == 7 ) OBS_CHAN=8
  IF( IRTYPE == 8 ) OBS_CHAN=8
            outunit=-1
  IF( IRTYPE == 7 .OR. IRTYPE == 8 ) IRTYPE = 0
  IF( IRTYPE == 11 ) THEN    ! 11=BUFR code 2048 for MHS  -> 15 in IFS
    IRTYPE = 15
    vals(14) = 15
    OBS_CHAN=5
  ENDIF
  DO i=1,numsats
   IF(isat == sats(i) .and. irtype == irtypes(i) ) outunit = 29 + i
  ENDDO


            IF (LFIRST) THEN                      ! First get pointers to radiances
         print * ,'  '
         print * ,' isat ,irtype ', isat ,irtype
         print * ,'  '
            CALL BUPRTBOX(KBOX,KAPP,KLEN,KBOXR,VALS64,CBOXN,CBOXU)
          kbox11=0        
          print * ,' bufr ',KBOX,KAPP,KLEN,ik,nrec,iend
!         do  ICOL = 1, KAPP   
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
       print * ,IA3VHRFGDEP,' 10   KA3VHRFGDEP            ! High resolution FG departure  (Before Ts and Tstratosphere replaced)'
       print * ,IA3VFC1DEP,'  11   KA3VFC1DEP             ! High resolution FG departure  (After ..)'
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
!             do  IROW = 1, KLEN 
!                 kbox11=kbox11+1 
!                 if(irow.le.kbox)print "(3i8,f10.2,2(a))"  ,irow ,kbox11,KBOXR(kbox11),vals(kbox11)
!             enddo 
!          enddo 
!           IF (LFIRST) THEN                      ! First get pointers to radiances

!             LFIRST = .FALSE.

!         print *, 'search' 
!         do  IROW = 1, KBOX11 
!         print '(2I8,F10.2,I8,F10.2,I8)' , &
!                      irow,KBOXR(irow),vals(irow),ktdexp(irow),VALUES(irow),iend
!         enddo
              kn = 0
              DO IROW = 1, KLEN                   ! Get row pointers to
                IF (KBOXR(IROW) == 12062) THEN    ! brightness temperature
                  kn = kn +1
                  IROWBT(kn) = IROW
!                 print * ,' 12062 ', kn ,IROWBT(kn)
                ENDIF
              ENDDO
  
   
              iist1 = irowbt(1)                   ! Get 1dvar/3dvar pointers       
              iiend1 = irowbt(27)
              iist3 = irowbt(1)  
              iiend3 = irowbt(20)
!             iistmd = irowdt(2)
!             WRITE(6,*)' 1DVAR start end rows=',iist1,iiend1
              if(lfirst)WRITE(6,*)' 3/4DVAR start end rows of data=',iist3,iiend3,' obs_chan ',obs_chan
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
          obs_rad=iist3

!f(lfirst)then
! loop over data items for channel q/c 

    do jx=iist3,iiend3
 
! -- Skip if something is missing.
        LLMISSING= &
              VALS(Jx+(IA3VBLFL-1)*KLEN).EQ.RVIND &
         .OR. VALS(jx+(IA3VDTEV-1)*KLEN).EQ.RVIND &
         .OR. VALS(jx+(IA3VDTST-1)*KLEN).EQ.RVIND &
         .OR. VALS(jx+(IA3VHRANDEP-1)*KLEN).EQ.RVIND
!        IF(LLMISSING) CYCLE getdata
!
! --  blacklisted data.
        IANRSTF=NINT(VALUES(IPANRSTF+(IK-1)*KEL))
        IANDSTF=NINT(VALS(jx+(IA3VDTST-1)*KLEN))
        LLBLACKLISTED=IBITS(IANDSTF,4,1).EQ.1 .OR. &
                     IBITS(IANRSTF,4,1).EQ.1
!     print *,'LLBLACKLISTED ',LLBLACKLISTED
       if(LLBLACKLISTED)icount_bl=icount_bl+1

! --  RDB-rejected data.
        I3VDTEV=NINT(VALS(jx+(IA3VDTEV-1)*KLEN))
        LLRDBREJ=IBITS(I3VDTEV,04,1).EQ.1

!     print*,' LLRDBREJ ',LLRDBREJ
! --  redundant data.
        IANREV=NINT(VALUES(IPANREV+(IK-1)*KEL))
        LLREDUNDANT=IBITS(I3VDTEV,13,1).EQ.1 &
            .OR.   IBITS(I3VDTEV,14,1).EQ.1 &
            .OR.   IBITS(I3VDTEV,18,1).EQ.1 &
            .OR.   IBITS(IANREV,10,1).EQ.1  

!      print*,' LLREDUNDANT ',LLREDUNDANT

! --  passive data.
        LLPASSIVE=IBITS(IANDSTF,2,1).EQ.1
!       print*,' LLPASSIVE ',LLPASSIVE

! -- Analysis and fg check flags.
        IFGQCFL=NINT(VALS(jx+(IA3VFGFL-1)*KLEN))

        IANQCFL=NINT(VALS(jx+(IA3VQCFL-1)*KLEN))

! -- VarQC check done if datum event 27 set. Skip if not.
        LL3VCHDONE=IBITS(I3VDTEV,27,1).EQ.1
!       print*,' LL3VCHDONE ',LL3VCHDONE

        LLREJECTED=IBITS(IANDSTF,3,1).EQ.1
!       print*,' LLREJECTED ',LLREJECTED


        LLVERCO=LLREJECTED .AND. IBITS(I3VDTEV,22,1).EQ.1
!       print*,' LLVERCO ',LLVERCO

        LLFGREJECTED=(LLREJECTED .AND. (IFGQCFL.EQ.2 .OR. IFGQCFL.EQ.3)) &
            .OR.   LLVERCO
! --  data by VarQC rejection flags.
        LLVARQC_FLAGGED=IANQCFL.NE.0
        LLVARQC_NOT_FLAGGED=.NOT.LLVARQC_FLAGGED

! -- Active?
        LLACTIVE=.false.
        IF(.NOT.LLFGREJECTED) THEN
          LLACTIVE=IBITS(IANDSTF,1,1).EQ.1
        ENDIF
!    print *,' LLACTIVE ',LLACTIVE
     if(LLACTIVE)icount_act=icount_act+1


! -- Used?
        LLUSED=LLACTIVE .AND. .NOT.LLREJECTED
!        print * ,' LLUSED ',LLUSED
       if(LLUSED)icount_used=icount_used+1

!    save channel q/c   
!   ifsflag(jx-iist3+1)=1
!   if (.not.LLFGREJECTED) ifsflag(jx-iist3+1)=ifsflag(jx-iist3+1)+10
!   if(LLACTIVE) ifsflag(jx-iist3+1)=ifsflag(jx-iist3+1)+100 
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

   enddo
!endif
!   extract rad bias
        obs_bias=obs_rad+((ICOLST(1)-1)*KLEN)
!   extract rad background dep 
          obs_dev =obs_rad+((ICOLST(2)-1)*KLEN)
!   extract rad anal       dep 
          an_obs_dev =obs_rad+((ICOLST(5))*KLEN)

              input_tovs = UNBUFR_BIAS(obs_rad,obs_rad+obs_chan-1,   &
                                       obs_bias,obs_bias+obs_chan-1, &
                                       obs_dev,obs_dev+obs_chan-1 , &
                                       an_obs_dev,an_obs_dev+obs_chan-1 , &
                                       pland,ptskin,pt2m,vals)
          
!load ifsflags for all the channels to header 

        do jx=1,obs_chan
           input_tovs%header(21+jx)=float(ifsflag(jx))
        enddo

    mclon=-input_tovs%long
    if(mclon < -180. )mclon=mclon + 360.

    obs_date=mod(input_tovs%year*10000+input_tovs%month*100+input_tovs%day,1000000)
    obs_time=input_tovs%hour*10000+input_tovs%min  *100+input_tovs%sec
    if(obs_time .le. 0)obs_time=0 

! set missing data and bad data to missing
    DO jx=1,obs_chan
       IF(input_tovs%brig_temp(jx) <  50. .or. input_tovs%brig_temp(jx) > 400. ) THEN
          input_tovs%brig_temp(jx) = RVIND
          input_tovs%deviation(jx) = RVIND
          input_tovs%an_deviation(jx) = RVIND
          input_tovs%bias_corr(jx) = RVIND
       ENDIF
    ENDDO

!   do jx=1,obs_chan
!      if(abs(input_tovs%bias_corr(jx)) > 100.)input_tovs%bias_corr(jx)=100
!      if(abs(input_tovs%deviation(jx)) > 100.)input_tovs%deviation(jx)=100
!   enddo
!   if(input_tovs%brig_temp(1) <= 150.) then
!           input_tovs%bias_corr(1)=0.
!           input_tovs%deviation(1)=0.
!   endif

!  get additional bias section from fb starting at 163
            input_tovs%bias_section(1:max_bias_section)=vals(bias_off:bias_off+max_bias_section-1)
 
!     if (  IMCIDAS == 1 .and. input_tovs%lat > -5. .and. input_tovs%lat < 10.  ) then
!   if (  IMCIDAS == 1 ) then
!
 ids=isat*100
 write(ids +irtype,'(2i2.2,i4,3(1x,i5) ,3(1x,f7.1),20(1x,i6,1x,i6,3(1x,f7.2)))')    &
              input_tovs%month,input_tovs%day,input_tovs%hour,isat,        &
!             int( input_tovs%scan_pos),input_tovs%land,input_tovs%T_skin,input_tovs%lat,mclon,       &
              int( input_tovs%scan_pos),input_tovs%land,input_tovs%bias_section(5)*100,input_tovs%lat,mclon,       &
         (jx,ifsflag(jx),&
         input_tovs%brig_temp(jx),&
         input_tovs%deviation(jx)-input_tovs%bias_corr(jx),&
         input_tovs%bias_corr(jx),&
          jx=1,obs_chan)
!  endif

! print * ,' input_tovs%brig_temp,input_tovs%deviation,input_tovs%bias_corr ' , &
!                     ((jx,ifsflag(jx),                                                &
!                    input_tovs%brig_temp(jx),input_tovs%deviation(jx),input_tovs%bias_corr(jx)),   &
!                       jx=1,obs_chan)

                        



   
!---------------------------------------------------------------------------
  
           IF (count < 20 ) THEN
             CALL PRINT_BIAS(input_tovs)
             print *,' count print bias ', count
             count = count + 1
           ENDIF
  
                NRECF1 = NRECF1 + 1
                IF (IZCOUNT1 == MAX_PROF) THEN
                  WRITE(6,*) ' ***Warning number of profiles exceeded MAX_PROF **'
                  WRITE(6,*) ' ***stopped collecting data **'
                  EXIT readloop
                ENDIF
                IZCOUNT1 = IZCOUNT1 + 1

  if(irtype == 6 )then

! delect  clw > .01

          lwp=99.

      if (input_tovs%brig_temp (3) < 280.0 .and. input_tovs%brig_temp  (4) < 280.0) then

         lwp = 4.2993 + 0.399635 * log(280.0 - input_tovs%brig_temp (3)) - 1.406920 * &
                    log(280.0 - input_tovs%brig_temp (4))

      endif
  endif

 if(irtype == 6 .and. lwp > .01 )then

    LFIRST = .FALSE.
    cycle   getdata

 else

   if(outunit .ne. -1 )then
      if(ivarqc == 1 )then
          if(ifsflag(8)  == 111) CALL WRITE_BIAS(UNIT=OUTUNIT,RADS=input_tovs)
        else
              CALL WRITE_BIAS(UNIT=OUTUNIT,RADS=input_tovs)
       endif
   endif
  endif
              LFIRST = .FALSE.
 ENDDO getdata
ENDDO readloop

        CALL PBCLOSE(IUNIT,IRET)


!---------------------------------------------------------------------------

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
 710  FORMAT(1X,F5.2,1X,13I8)
      WRITE(6,*)' TOTAL NUMBER OF 3/4DVAR OBS ', i3dvar1+i3dvar2
      print * ,' icount_bl ',icount_bl
      print * ,' icount_used ',icount_used
      print * ,' icount_act ',icount_act
!   ENDDO innerloop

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
        OPEN(UNIT=69+i,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
        DO iband=1,6
           WRITE(69+i,1001) jyear,jmon,jday,itim      ,&
                            irtype,sats(i),iband,-9999,-9999,0
        ENDDO
 1001   FORMAT(4i6,i3,i5,i3,i9,i9,i4)
        CLOSE(69+i)

        OPEN(UNIT=79+i,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND')
        DO iband=1,6
           WRITE(79+i,1001) jyear,jmon,jday,itim      ,&
                            irtype,sats(i),iband,-9999,-9999,0
        ENDDO
        CLOSE(79+i)
     ENDDO
!    write error message to standard error file/standard output file
     WRITE(0,*) 'no output records, input data file empty ?! NREC/IZCOUNT1= ',&
                NREC,IZCOUNT1

  ENDIF

!   JDAY = JDAY + IDYINC
!   IF (JDAY > IDYMON(JMON)) THEN
!     JDAY = 1
!     JMON = JMON + 1
!     IF (JMON > 12) THEN
!       JMON = 1
!       JYEAR = JYEAR + 1
!     ENDIF
!   ENDIF
!   ILFN = JYEAR*10000 + JMON*100 + JDAY
!   WRITE (7,*) 'NEW DATE           ', ILFN
!   WRITE (8,*) 'NEW DATE           ', ILFN
!   IF (ILFN > ILFNZ) EXIT mainloop
! ENDDO mainloop
    CLOSE(5000)
    CLOSE(5001)
    CLOSE(5002)
    CLOSE(5003)
    CLOSE(5004)

  STOP
  END

!-------------------------------------------------------------------      

      SUBROUTINE APP3V(LD4V,KVIND,RVIND &
                     ,KELEM,KVALS,KAPP,KBOX,KLEN,KBOXR,VALS &
                     ,KA3VFIFL,KA3VFGFL,KA3VDPFL,KA3VQCFL,KA3VBLFL &
                     ,KA3VDTEV,KA3VBLEV,KA3VSYDTEV,KA3VDTST &
                     ,KA3VHRFGDEP,KA3VFC1DEP,KA3VFC2DEP &
                     ,KA3VLRANDEP,KA3VHRANDEP,KA3VPGE &
                     ,KA3VFGER,KA3VOBER,KA3VPEER,KA3VFIER,KA3VREER &
                     ,LDFAIL)
      IMPLICIT LOGICAL (L)
      DIMENSION KBOXR(*),VALS(KVALS)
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
