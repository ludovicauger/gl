PROGRAM LSMIX

! Purpose :
! -------
!   LSMIX - program for spectrally mixing fields from one file (typically host model)
!           with fields from a second file (typically own model)
!           writing resulting fields to a third file
!           Fields not mixed are not touched, copy file2 to file3 before running the program.
!         - The program can also be used to convert Q between gridpoint and spectral space (both ways).
!           In that case L_MIX should be set to .false., and only FILE1 (input) and FILE2 (output) should
!           be given. In addition, L_Q_SPOUT determines whether Q will be spectral (T) or gridpoint (F) on output.

! Interface :
! ---------
!   MAIN PROGRAM LSMIX

! Externals :
! ---------
!   ABOR1
!   ECHIEN
!   ERIEN
!   ELLIPS
!   FACILE
!   FADIES
!   FAGOTE
!   FAIENC
!   FAIRME
!   FAITOU
!   FALIMU
!   FANDAR
!   FANION
!   FAVORI
!   POSNAM
!   UPDCAL
!   SETUP_TRANS0
!   ESETUP_TRANS
!   EINV_TRANS
!   EDIR_TRANS

! Method :
! ------
!   The program computes:
!      field3 = w*field1 + (1-w)*field2, where w = w_hor*w_vert,
!               w_hor depends on wave number
!               w_vert depends on level in the vertival, typically 1 at top and 0 at surface  
!   Before running this program copy file2 onto file3!

! Reference :
! ---------

! Author :
! ------
!   7.11.2017 Ole Vignes

! Modifications :
! -------------
! 
! End Modifications
!-----------------------------------------------------------------------------

USE PARKIND1   , ONLY : JPIM     ,JPRB
USE YOMHOOK    , ONLY : LHOOK    ,DR_HOOK
USE YOMCST     , ONLY : RPI      ,RA
USE YOMCST_IFSAUX, ONLY: XRPI    , XRA
!-----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),PARAMETER :: JPFILES   =  3  ! number of FA files to read
INTEGER(KIND=JPIM),PARAMETER :: JPLENFRAME= 16  ! length of a FA file frame
INTEGER(KIND=JPIM),PARAMETER :: JPLENFNAME=256  ! max. length of a FA filename
INTEGER(KIND=JPIM),PARAMETER :: JPULOUT   =  6  ! output logical unit number
INTEGER(KIND=JPIM),PARAMETER :: JPULNAM   =  4  ! namelist logical unit number

INTEGER(KIND=JPIM),PARAMETER :: JPXGEO    = 18  ! FA software parameters
INTEGER(KIND=JPIM),PARAMETER :: JPXPAH    =  8  ! FA software parameters 
INTEGER(KIND=JPIM),PARAMETER :: JPLENDATE = 11  ! FA software parameters

INTEGER(KIND=JPIM),PARAMETER :: JPX_YLFA  =  5  ! dimension of YLFA structure

INTEGER(KIND=JPIM) :: IYEAR,IMONTH,IDAY,IHOUR,IMIN,INC
INTEGER(KIND=JPIM) :: IREP,INGRIB,INBITS,INBPDG,INBCSP
INTEGER(KIND=JPIM) :: ISTRON,IPUILA,IDMOPL
INTEGER(KIND=JPIM) :: IMAX,IINF,IPFILES
INTEGER(KIND=JPIM) :: INLATI,INXLON,INIVER,ITRONC,ITYPTR
INTEGER(KIND=JPIM) :: IUL(JPFILES)
INTEGER(KIND=JPIM) :: IDATEF(JPLENDATE,JPFILES)
INTEGER(KIND=JPIM) :: INLOPA(JPXPAH)
INTEGER(KIND=JPIM) :: IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON,IGPTOTG,ISPEC2G
INTEGER(KIND=JPIM) :: ISMAX,IMSMAX,INMAX,IKLS,IKHR
INTEGER(KIND=JPIM) :: J,JF

INTEGER(KIND=JPIM) :: ILMO(12)

INTEGER(KIND=JPIM), ALLOCATABLE :: IISMAX(:),IISNAX(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ILOEN(:),IDIM0GG(:)

REAL(KIND=JPRB) :: ZREF,ZSCAL,ZEPS
REAL(KIND=JPRB) :: ZSINLA(JPXGEO)
REAL(KIND=JPRB) :: ZERESLS,ZVEXP,ZWWRK,ZWVER,ZWHOR,ZWTOT

REAL(KIND=JPRB),ALLOCATABLE :: ZVALH(:),ZVBH(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGP(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPEC1(:),ZSPEC2(:),ZSPEC3(:)

LOGICAL :: LLMAP
LOGICAL :: L_MIX,L_NH,L_Q,L_PS,L_NOCHKDAT,L_GPSMO,L_Q_SPOUT

CHARACTER(LEN=        16) :: CLVT(JPFILES)
CHARACTER(LEN=JPLENFRAME) :: CLFRAME(JPFILES)
CHARACTER(LEN=JPLENFNAME) :: CLFNAME(JPFILES),CLF

TYPE FA_FIELD  
  CHARACTER(LEN= 4) :: CLPREF  
  CHARACTER(LEN=12) :: CLSUFF
END TYPE FA_FIELD

TYPE(FA_FIELD) :: YLFA(JPX_YLFA)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

NAMELIST/NAMLSMIX/ CLFNAME,ZERESLS,ZVEXP, &
 & L_MIX,L_NH,L_Q,L_PS,L_NOCHKDAT,L_GPSMO,L_Q_SPOUT

!-----------------------------------------------------------------------------
#include "echien.h"
#include "abor1.intfb.h"
#include "updcal.intfb.h"
#include "posnam.intfb.h"
#include "setup_trans0.h"
#include "esetup_trans.h"
#include "edir_trans.h"
#include "einv_trans.h"

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LSMIX',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

!        0.  Defaults and namelist initialization
!            ------------------------------------

IPFILES = JPFILES
DO JF=1,JPFILES
  IUL(JF)=10+JF
  WRITE(CLFRAME(JF),'(''CADRE_LECTURE'',I3.3)') JF
ENDDO

ZSCAL=100._JPRB
ZEPS =1.E-06_JPRB

! get xrd limits
CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)

! get global packing defaults:
!   IPUILA - starting value for searching optimal Laplacian power
!   IDMOPL - search depth (in both directions)
CALL FAVORI(INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)

!!CALL SUCST() ! Still needed for at least RPI and RA.
! However these variables are used only to check the files frames 
! with a threshold => instead of getting into trouble calling SUCST,
! RPI, RA and RDAY are hard-coded. Later a low-level module should 
! setup and initialize these variables.
RPI=2.0_JPRB*ASIN(1.0_JPRB)
RA=6371229._JPRB
XRPI=RPI ! for echien
XRA=RA ! for echien 

! set default values
DO JF=1,JPFILES
  CLFNAME(JF)=''
ENDDO
L_MIX = .TRUE.     ! large scale mixing is the default
ZERESLS = 0.9_JPRB
ZVEXP  = 2.0_JPRB
L_NH   = .FALSE.
L_Q    = .FALSE.
L_PS   = .FALSE.
L_NOCHKDAT= .FALSE.
L_GPSMO = .FALSE.
L_Q_SPOUT = .FALSE.

! read namelist (file names, sign, groups of fields to be blended)
CALL POSNAM(JPULNAM,'NAMLSMIX')
READ(JPULNAM,NAMLSMIX)

IF (.NOT. L_MIX) L_Q = .TRUE.   ! if no lsmix at least handle Q

IF (L_MIX) THEN
   WRITE(JPULOUT,*) 'ZERESLS   =',ZERESLS
   WRITE(JPULOUT,*) 'ZVEXP     =',ZVEXP
   WRITE(JPULOUT,*) 'L_NH      =',L_NH
   WRITE(JPULOUT,*) 'L_PS      =',L_PS
ENDIF
WRITE(JPULOUT,*) 'L_Q       =',L_Q
WRITE(JPULOUT,*) 'L_GPSMO   =',L_GPSMO
WRITE(JPULOUT,*) 'L_Q_SPOUT =',L_Q_SPOUT

! check namelist settings
IF (L_MIX .AND. L_NOCHKDAT) THEN
  WRITE(JPULOUT,*) &
   & 'L_NOCHKDAT=.TRUE., DIFFERENCES OF DATES BETWEEN FILES WILL BE SHOWN'
  WRITE(JPULOUT,*) &
   & 'BUT WON''T CAUSE A FATAL ERROR.'
ENDIF

!-----------------------------------------------------------------------------

!*       1.  Opening the Arpege/Aladin files - various checks
!            ------------------------------------------------

INIVER=IMAXLEV
ALLOCATE(ZVALH(0:IMAXLEV),ZVBH(0:IMAXLEV))

DO JF=1,JPFILES

  ! Without mixing it is enough to specify FILE1 and possibly also FILE2
  IF (.NOT.L_MIX .AND. JF>1 .AND. LEN_TRIM(CLFNAME(JF))==0) THEN
     IPFILES = JF-1
     EXIT
  ENDIF

  ! Open file
  CLF = CLFNAME(JF)
  IMAX=1
  CALL FAITOU(IREP,IUL(JF),.TRUE.,CLF,'OLD',.FALSE.,.FALSE.,0,IMAX,&
   & IMAX,CLFRAME(JF))
  IF (IREP /= 0) THEN
    WRITE(JPULOUT,*) &
     & 'PROBLEM WITH OPENING ',TRIM(CLF),', ERROR CODE:',IREP
    CALL ABOR1('LSMIX: PROBLEM OPENING A FILE')
  ENDIF

  ! read forecast start time and range
  CALL FADIES(IREP,IUL(JF),IDATEF(1,JF))
  IF (IREP /= 0) THEN
    WRITE(JPULOUT,*) &
     & 'CANNOT READ DATE FROM FILE ',TRIM(CLF),', ERROR CODE:',IREP
    CALL ABOR1('LSMIX: PROBLEM READING DATE')
  ENDIF

  ! convert them to validity time
  IYEAR =IDATEF(1,JF)
  IMONTH=IDATEF(2,JF)
  IDAY  =IDATEF(3,JF)
  IHOUR =MOD(IDATEF(4,JF)+IDATEF(7,JF),24)
  IMIN  =IDATEF(5,JF)
  INC   =(IDATEF(4,JF)+IDATEF(7,JF))/24
  IF (INC /= 0) THEN
    CALL UPDCAL(IDATEF(3,JF),IDATEF(2,JF),IDATEF(1,JF), &
     & INC,IDAY,IMONTH,IYEAR,ILMO,JPULOUT)
    IDATEF(1,JF)=IYEAR
    IDATEF(2,JF)=IMONTH
    IDATEF(3,JF)=IDAY
  ENDIF
  IDATEF(4,JF)=IHOUR
  IDATEF(7,JF)=0
  WRITE(CLVT(JF),'(I4.4,''-'',I2.2,''-'',I2.2,1X,I2.2,'':'',I2.2)') &
   & IYEAR,IMONTH,IDAY,IHOUR,IMIN

  ! Check framework
  IF (JF == 1) THEN
    ! Get dimensioning from 1st opened file
    CALL ERIEN(CLFRAME(JF),ITYPTR,LLMAP,ITRONC,INLATI,INXLON,INLOPA,&
    & ZSINLA,INIVER,ZREF,ZVALH,ZVBH,ZEPS,JPULOUT)
  ELSE
    ! Check dimensioning against 1st opened file
    CALL ECHIEN(CLFRAME(JF),ITYPTR,LLMAP,ITRONC,INLATI,INXLON,INLOPA,&
    & ZSINLA,INIVER,ZREF,ZVALH,ZVBH,0,ZEPS,JPULOUT)
  ENDIF
ENDDO

IF (L_MIX) THEN
   WRITE(JPULOUT,*) 'VALIDITY TIMES:'
   DO JF=1,IPFILES
      WRITE(JPULOUT,*) CLVT(JF),' (FILE=',TRIM(CLFNAME(JF)),')'
   ENDDO
ENDIF

DO JF=2,IPFILES
  IF ( CLVT(1) /= CLVT(JF) ) THEN
    IF (L_NOCHKDAT) THEN
      WRITE(JPULOUT,*) 'VALIDITY TIMES ARE NOT THE SAME.'
      WRITE(JPULOUT,*) 'HOPE YOU KNOW WHAT YOU ARE DOING!'
      EXIT
    ELSE
      CALL ABOR1('LSMIX: DATES DO NOT MATCH')
    ENDIF
  ENDIF
ENDDO

!-----------------------------------------------------------------------------

!*       2.  Date correction & allocations
!            -----------------------------

! for final summation convert forecast start time and range
! to validity time (as in analysis)
!!IDATEF( 8,JPFILES)=0
!!IDATEF( 9,JPFILES)=1
!!IDATEF(10,JPFILES)=0
!!IDATEF(11,JPFILES)=0
!!WRITE(JPULOUT,*) 'CORRECTED IDATEF: ',IDATEF(:,JPFILES)
!!OV: do not change output file time
!!IREP=0
!!CALL FANDAR(IREP,IUL(JPFILES),IDATEF(1,JPFILES))
!!IF (IREP /= 0) THEN
!!   CLF=CLFNAME(JPFILES)
!!   WRITE(JPULOUT,*) &
!!        & 'CANNOT CORRECT DATE IN FILE ',TRIM(CLF),', ERROR CODE:',IREP
!!   CALL ABOR1('LSMIX: PROBLEM WRITING DATE')
!!ENDIF

ISMAX =ITRONC
IMSMAX=ITYPTR
ALLOCATE(IISMAX(0:ISMAX),IISNAX(0:IMSMAX))
ALLOCATE(IDIM0GG(0:IMSMAX))
CALL ELLIPS(ISMAX,IMSMAX,IISNAX,IISMAX)
ISPEC2G=0
DO J=0,IMSMAX
  IDIM0GG(J)=ISPEC2G+1
  ISPEC2G=ISPEC2G+4*(IISNAX(J)+1)
ENDDO
ALLOCATE(ZSPEC1(ISPEC2G),ZSPEC2(ISPEC2G),ZSPEC3(ISPEC2G))

IGPTOTG=INLATI*INXLON
ALLOCATE(ZGP(IGPTOTG))

! set up spectral <-> gridpoint transforms
ALLOCATE(ILOEN(INLATI))
ILOEN(:) = INXLON
CALL SETUP_TRANS0(LDMPOFF=.TRUE.)
CALL ESETUP_TRANS(KMSMAX=IMSMAX,KSMAX=ISMAX,KDGUX=INLATI,KDGL=INLATI, &
     KLOEN=ILOEN,PEXWN=1.0_JPRB,PEYWN=1.0_JPRB)

INMAX = NINT(SQRT(REAL(ISMAX,JPRB)*REAL(IMSMAX,JPRB)))
ZWWRK = SQRT(ZSINLA(7)*ZSINLA(8))/(ZERESLS*111111.1_JPRB)
IKLS = NINT(0.9_JPRB*REAL(INMAX,JPRB)*ZWWRK)
IKHR = NINT(1.1_JPRB*REAL(INMAX,JPRB)*ZWWRK)
IF (L_MIX) THEN
   WRITE(JPULOUT,*) 'MIXING SCALES FROM FILE1 AND FILE2 INTO FILE3'
   WRITE(JPULOUT,*) 'TOTAL (1D) WAVES:', INMAX
   WRITE(JPULOUT,*) 'WAVES FROM FILE1, 0 TO:', IKLS
   WRITE(JPULOUT,*) 'WAVES FROM FILE2, FROM:', IKHR
   WRITE(JPULOUT,*) 'MIX OF SURFACE PRESSURE:', L_PS
   WRITE(JPULOUT,*) 'LEVEL,ALH,BH:'
   DO J=0,INIVER
      WRITE(JPULOUT,*) J,ZVALH(J),ZVBH(J)
   ENDDO
ENDIF
!!WRITE(JPULOUT,*) 'LEVEL     WEIGHT OF ALBC WAVE 0'

!-----------------------------------------------------------------------------

!*       3.  Read/write fields and combine them
!            ----------------------------------

IF (L_MIX) THEN
   JF = 3
   YLFA(1)%CLPREF='S'
   YLFA(1)%CLSUFF='WIND.U.PHYS'
   YLFA(2)%CLPREF='S'
   YLFA(2)%CLSUFF='WIND.V.PHYS'
   YLFA(3)%CLPREF='S'
   YLFA(3)%CLSUFF='TEMPERATURE'
ELSE
   JF = 0
ENDIF

IF (L_Q) THEN
   JF = JF + 1
   YLFA(JF)%CLPREF='S'
   YLFA(JF)%CLSUFF='HUMI.SPECIFI'
ENDIF

IF (L_MIX .AND. L_PS) THEN
   JF = JF + 1
   YLFA(JF)%CLPREF='SURF'
   YLFA(JF)%CLSUFF='PRESSION'
ENDIF

CALL MIX_FIELD(JF)

IF (L_MIX .AND. L_NH) THEN

   YLFA(1)%CLPREF='S'
   YLFA(1)%CLSUFF='PRESS.DEPART'

   YLFA(2)%CLPREF='S'
   YLFA(2)%CLSUFF='VERTIC.DIVER'

   CALL MIX_FIELD(2)

ENDIF


!-----------------------------------------------------------------------------

!*       4.  Close all files / Deallocate
!            ----------------------------

DO JF=1,IPFILES
  CALL FAIRME(IREP,IUL(JF),'KEEP')
ENDDO

DEALLOCATE(IISMAX,IISNAX)
DEALLOCATE(ZVALH,ZVBH)
DEALLOCATE(ILOEN,IDIM0GG)
DEALLOCATE(ZGP)
DEALLOCATE(ZSPEC1,ZSPEC2,ZSPEC3)

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LSMIX',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

CONTAINS

! Private subroutines/functions
! -----------------------------

SUBROUTINE MIX_FIELD(KFLD)

INTEGER(KIND=JPIM), INTENT(IN) :: KFLD

INTEGER(KIND=JPIM) :: ILEV,IPUILB,IKSTAR,II
INTEGER(KIND=JPIM) :: JFLD,JLEV,JM,JN,JX,JY

LOGICAL :: LLEXIS,LLCOSP

REAL(KIND=JPRB),ALLOCATABLE :: ZGPBUF(:,:,:),ZSPBUF(:,:),ZGPT(:)
REAL(KIND=JPRB) :: ZAF,ZBF

CHARACTER(LEN=16) :: CLRECN

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LSMIX:MIX_FIELD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

ALLOCATE(ZGPBUF(IGPTOTG,1,1))
ALLOCATE(ZSPBUF(1,ISPEC2G))
IF (L_GPSMO) ALLOCATE(ZGPT(IGPTOTG))

LOOP_LEVELS: DO JLEV=1,INIVER
  LOOP_FIELDS: DO JFLD=1,KFLD

    IF (YLFA(JFLD)%CLPREF=='S') THEN
      ILEV=JLEV
    ELSE
      IF(JLEV>1) CYCLE
      ILEV=0
    ENDIF

    ! determine record name
    IF (ILEV == 0) THEN
      WRITE(CLRECN,'(2A)') TRIM(YLFA(JFLD)%CLPREF),TRIM(YLFA(JFLD)%CLSUFF)
    ELSE
      WRITE(CLRECN,'(A,I3.3,A)') 'S',ILEV,TRIM(YLFA(JFLD)%CLSUFF)
    ENDIF
    WRITE(JPULOUT,*) 'TREATING FIELD: ',TRIM(CLRECN)

    ! determine target data type (spectral/gridpoint) and packing
    CALL FANION(IREP,IUL(IPFILES),YLFA(JFLD)%CLPREF,ILEV,YLFA(JFLD)%CLSUFF, &
     & LLEXIS,LLCOSP,INGRIB,INBITS,ISTRON,IPUILB)
    CLF=CLFNAME(IPFILES)
    IF (IREP /= 0) THEN
      WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' INFO FROM ', &
       & TRIM(CLF),', ERROR CODE:',IREP
      CALL ABOR1('LSMIX: PROBLEM READING A FILE')
    ELSEIF (.NOT.LLEXIS) THEN
      WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' INFO FROM ', &
       & TRIM(CLF),', RECORD IS MISSING!'
      CALL ABOR1('LSMIX: MISSING RECORD')
    ENDIF

    ! initialize fields to zero (why?)
    DO J=1,ISPEC2G
       ZSPEC1(J)=0._JPRB
       ZSPEC2(J)=0._JPRB
       ZSPEC3(J)=0._JPRB
    ENDDO
    DO J=1,IGPTOTG
       ZGP(J)=0._JPRB
    ENDDO

    ! read 1st field
    IF (LLCOSP) THEN
       CALL FACILE(IREP,IUL(1),YLFA(JFLD)%CLPREF,ILEV,YLFA(JFLD)%CLSUFF, &
            & ZSPEC1,LLCOSP)
    ELSE
       !- GP field, transform to spectral and reorder
       CALL FACILE(IREP,IUL(1),YLFA(JFLD)%CLPREF,ILEV,YLFA(JFLD)%CLSUFF, &
            & ZGP,LLCOSP)
       ZGPBUF(:,1,1) = ZGP(:)
       CALL EDIR_TRANS(PGP=ZGPBUF,PSPSCALAR=ZSPBUF)
       CALL SP_REORD(1,ZSPEC1,ZSPBUF,.FALSE.)
    ENDIF
    IF (IREP /= 0) THEN
       CLF=CLFNAME(1)
       WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' FROM ', &
            & TRIM(CLF),', ERROR CODE:',IREP
       CALL ABOR1('LSMIX: PROBLEM READING A FILE')
    ENDIF

    ! read 2nd field
    IF (L_MIX) THEN
       IF (LLCOSP) THEN
          CALL FACILE(IREP,IUL(2),YLFA(JFLD)%CLPREF,ILEV,YLFA(JFLD)%CLSUFF, &
               & ZSPEC2,LLCOSP)
       ELSE
          !- GP field, transform to spectral and reorder
          CALL FACILE(IREP,IUL(2),YLFA(JFLD)%CLPREF,ILEV,YLFA(JFLD)%CLSUFF, &
               & ZGP,LLCOSP)
          ZGPBUF(:,1,1) = ZGP(:)
          CALL EDIR_TRANS(PGP=ZGPBUF,PSPSCALAR=ZSPBUF)
          CALL SP_REORD(1,ZSPEC2,ZSPBUF,.FALSE.)
       ENDIF
       IF (IREP /= 0) THEN
          CLF=CLFNAME(2)
          WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' FROM ', &
               & TRIM(CLF),', ERROR CODE:',IREP
          CALL ABOR1('LSMIX: PROBLEM READING A FILE')
       ENDIF
    ENDIF

    ! combine fields
    IF (L_MIX) THEN
       IF ( ILEV == 0 ) THEN
          ZWVER = 1.0_JPRB
       ELSE
          ZWVER = 1.0_JPRB - (ZVALH(ILEV)+ZVBH(ILEV))**ZVEXP
       ENDIF
       II = 0
       DO JN = 0,ISMAX
          DO JM = 0,IISMAX(JN)
             ZWWRK = SQRT( (REAL(JN,JPRB)/REAL(ISMAX,JPRB))**2 + &
                  &            (REAL(JM,JPRB)/REAL(IMSMAX,JPRB))**2 )
             IKSTAR = NINT(REAL(INMAX,JPRB)*ZWWRK)
             IF (IKSTAR <= IKLS) THEN
                ZWHOR = 1.0_JPRB
             ELSEIF (IKSTAR >= IKHR) THEN
                ZWHOR = 0.0_JPRB
             ELSE
                ZWHOR = REAL(IKHR-IKSTAR,JPRB)/REAL(IKHR-IKLS,JPRB)
             ENDIF
             ZWTOT = ZWVER*ZWHOR
             ! Do the mixing for this set of wave numbers
             DO J=1,4
                ZSPEC3(II+J) = ZWTOT*ZSPEC1(II+J) + (1.0_JPRB-ZWTOT)*ZSPEC2(II+J)
             ENDDO
             II = II + 4
!!!!!!          IF(JFLD==1)WRITE(JPULOUT,*)'M,N,MN1D,WV,WH,WT:',JM,JN,IKSTAR,ZWVER,ZWHOR,ZWTOT
          ENDDO
       ENDDO
       IF (II /= ISPEC2G) THEN
          CALL ABOR1('INTERNAL ERROR MIXING FIELDS')
       ENDIF
    ELSE
       ZSPEC3(:) = ZSPEC1(:)
    ENDIF

    ! transfer packing info
    CALL FAGOTE(IREP,IUL(IPFILES),INGRIB,INBITS,INBITS,ISTRON,IPUILA,IDMOPL)

    ! (re)write output record
    IF (YLFA(JFLD)%CLSUFF == 'HUMI.SPECIFI') LLCOSP = L_Q_SPOUT
    IF (LLCOSP) THEN
       CALL FAIENC(IREP,IUL(IPFILES),YLFA(JFLD)%CLPREF,ILEV,YLFA(JFLD)%CLSUFF, &
            & ZSPEC3,LLCOSP)
    ELSE
       CALL SP_REORD(1,ZSPEC3,ZSPBUF,.TRUE.)
       CALL EINV_TRANS(PSPSCALAR=ZSPBUF,PGP=ZGPBUF)
       IF (L_GPSMO) THEN
          ZGPT(:) = ZGPBUF(:,1,1)
          II=0
          DO JY=1,INLATI
             DO JX=1,INXLON
                II = II + 1
                IF (JX==1.OR.JX==INXLON.OR.JY==1.OR.JY==INLATI) THEN
                   ZGP(II) = ZGPT(II)
                ELSE
                   ZGP(II) = ( 4.0_JPRB*ZGPT(II) + 2.0_JPRB*( ZGPT(II-1) + ZGPT(II+1) + &
                        & ZGPT(II-INXLON) + ZGPT(II+INXLON) ) + ZGPT(II-INXLON-1) + &
                        & ZGPT(II-INXLON+1) + ZGPT(II+INXLON-1) + ZGPT(II+INXLON+1) )/16.0_JPRB
                ENDIF
             ENDDO
          ENDDO
       ELSE
          ZGP(:) = ZGPBUF(:,1,1)
       ENDIF
       CALL FAIENC(IREP,IUL(IPFILES),YLFA(JFLD)%CLPREF,ILEV,YLFA(JFLD)%CLSUFF, &
            & ZGP,LLCOSP)
    ENDIF
    IF (IREP /= 0) THEN
      CLF=CLFNAME(IPFILES)
      WRITE(JPULOUT,*) 'CANNOT WRITE ',TRIM(CLRECN),' TO ', &
       & TRIM(CLF),', ERROR CODE:',IREP
      CALL ABOR1('LSMIX: PROBLEM WRITING A FILE')
    ENDIF

  ENDDO LOOP_FIELDS
ENDDO LOOP_LEVELS

IF(ALLOCATED(ZGPT)) DEALLOCATE(ZGPT)
IF(ALLOCATED(ZGPBUF)) DEALLOCATE(ZGPBUF)
IF(ALLOCATED(ZSPBUF)) DEALLOCATE(ZSPBUF)

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LSMIX:MIX_FIELD',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

END SUBROUTINE MIX_FIELD

SUBROUTINE SP_REORD(KFLEV,SPF,SPM,LDFILE2MOD)

  INTEGER(KIND=JPIM), INTENT(IN) :: KFLEV
  REAL(KIND=JPRB), INTENT(INOUT) :: SPF(ISPEC2G)
  REAL(KIND=JPRB), INTENT(INOUT) :: SPM(KFLEV,ISPEC2G)
  LOGICAL, INTENT(IN) :: LDFILE2MOD

  INTEGER(KIND=JPIM) :: II,JM,JN,ISP,JLEV

  II=0
  IF (LDFILE2MOD) THEN
     DO JN=0,ISMAX
        DO JM=0,IISMAX(JN)
           ISP=IDIM0GG(JM)+4*JN
           II=II+4
           DO JLEV=1,KFLEV
              SPM(JLEV,ISP:ISP+3)=SPF(II-3:II)
           ENDDO
        ENDDO
     ENDDO
  ELSE
     DO JN=0,ISMAX 
        DO JM=0,IISMAX(JN)
           ISP=IDIM0GG(JM)+4*JN
           II=II+4
           DO JLEV=1,KFLEV
              SPF(II-3:II)=SPM(JLEV,ISP:ISP+3)
           ENDDO
        ENDDO
     ENDDO
  ENDIF

END SUBROUTINE SP_REORD

END PROGRAM LSMIX
