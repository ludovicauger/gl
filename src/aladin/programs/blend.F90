PROGRAM BLEND

! Purpose :
! -------
!   BLEND - program for blending two ALADIN files

! Interface :
! ---------
!   MAIN PROGRAM BLEND

! Externals :
! ---------
!   ABOR1
!   ECHIEN 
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

! Method :
! ------
!   Before running this program copy fname1 onto fname3!
!   On output fname3 will contain the linear combination
!   fname1+z_nsign*fname2 for all specified groups of model
!   prognostic fields. When z_nsign is zero, fields will be
!   just copied from fname2 (NOT from fname1 where they are
!   allowed to be missing in this case) to fname3.

! Reference :
! ---------

! Author :
! ------
!   ??-???-2000 LACE Team (ALADIN Project)

! Modifications :
! -------------
!   29-Apr-2005 C. Fischer   - include Lopez microphysics fields
!   04-Nov-2007 O. Spaniel   - removing of severe breaks of coding norms
!   17-Jun-2009 R. El Khatib - replace parameters by allocatable arrays,
!                              cleanings
!   05-Aug-2010 J. Masek     - preserved packing, added 3MT fields,
!                              modularized blending part, date manipulations
!                              without functions from fcttim.h, added
!                              possibility to copy fields
!   01-Mars-2011 O.Riviere   - initialization of Pi inside yomcst_ifsaux for echien
!   25-Nov-2014  Y.Bouteloup - PCMT variables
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

INTEGER(KIND=JPIM),PARAMETER :: JPX_YLFA  =  6  ! dimension of YLFA structure

INTEGER(KIND=JPIM) :: IYEAR,IMONTH,IDAY,IHOUR,IMIN,INC
INTEGER(KIND=JPIM) :: IREP,INGRIB,INBITS,INBPDG,INBCSP
INTEGER(KIND=JPIM) :: ISTRON,IPUILA,IDMOPL
INTEGER(KIND=JPIM) :: IMAX,IINF,IFIRST
INTEGER(KIND=JPIM) :: INLATI,INXLON,INIVER,ITRONC,ITYPTR
INTEGER(KIND=JPIM) :: IUL(JPFILES)
INTEGER(KIND=JPIM) :: IDATEF(JPLENDATE,JPFILES)
INTEGER(KIND=JPIM) :: INLOPA(JPXPAH)
INTEGER(KIND=JPIM) :: IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON,IGPTOTG,ISPEC2G
INTEGER(KIND=JPIM) :: ISMAX,IMSMAX
INTEGER(KIND=JPIM) :: J,JF

INTEGER(KIND=JPIM) :: ILMO(12)

INTEGER(KIND=JPIM), ALLOCATABLE :: IISMAX(:),IISNAX(:)

REAL(KIND=JPRB) :: ZREF,ZSCAL,ZEPS
REAL(KIND=JPRB) :: ZSINLA(JPXGEO)
REAL(KIND=JPRB) :: Z_NSIGN

REAL(KIND=JPRB),ALLOCATABLE :: ZVALH(:),ZVBH(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGP1(:),ZGP2(:),ZGP3(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPEC1(:),ZSPEC2(:),ZSPEC3(:)

LOGICAL :: LLCOPY,LLMAP
LOGICAL :: L_HYDRO,L_NH,L_Q,L_LOPEZ,L_AROME,L_TKE,L_3MT,L_NOCHKDAT,L_PCMT, &
         & L_CLOUD_FRACTI,L_SCREEN

CHARACTER(LEN=        16) :: CLVT(JPFILES)
CHARACTER(LEN=JPLENFRAME) :: CLFRAME(JPFILES)
CHARACTER(LEN=JPLENFNAME) :: CLFNAME(JPFILES),CLF

TYPE FA_FIELD  
  CHARACTER(LEN= 4) :: CLPREF  
  CHARACTER(LEN=13) :: CLSUFF
END TYPE FA_FIELD

TYPE(FA_FIELD) :: YLFA(JPX_YLFA)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

NAMELIST/NAMBLEND/ CLFNAME,Z_NSIGN, &
 & L_HYDRO,L_NH,L_Q,L_LOPEZ,L_AROME,L_TKE,L_3MT,L_NOCHKDAT,L_PCMT, &
 & L_CLOUD_FRACTI,L_SCREEN

!-----------------------------------------------------------------------------
#include "echien.h"
#include "abor1.intfb.h"
#include "updcal.intfb.h"
#include "posnam.intfb.h"

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLEND',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

!        0.  Defaults and namelist initialization
!            ------------------------------------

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
RA =6371229._JPRB
XRPI=RPI ! for echien
XRA=RA ! for echien 
!!RCORIOI=1._JPRB ! This program is not yet supposed to run on an exoplanet ;-)
!!RPLRADI=1._JPRB ! This program is not yet supposed to run on an exoplanet ;-)

! set default values
DO JF=1,JPFILES
  CLFNAME(JF)=''
ENDDO
Z_NSIGN   =0._JPRB
L_HYDRO   =.FALSE.
L_NH      =.FALSE.
L_Q       =.FALSE.
L_LOPEZ   =.FALSE.
L_AROME   =.FALSE.
L_TKE     =.FALSE.
L_CLOUD_FRACTI =.FALSE.
L_3MT     =.FALSE.
L_NOCHKDAT=.FALSE.
L_PCMT    =.FALSE.
L_SCREEN=.FALSE.

! read namelist (file names, sign, groups of fields to be blended)
CALL POSNAM(JPULNAM,'NAMBLEND')
READ(JPULNAM,NAMBLEND)

WRITE(JPULOUT,*) 'Z_NSIGN=',Z_NSIGN
WRITE(JPULOUT,*) 'L_HYDRO=',L_HYDRO
WRITE(JPULOUT,*) 'L_NH   =',L_NH
WRITE(JPULOUT,*) 'L_Q    =',L_Q
WRITE(JPULOUT,*) 'L_LOPEZ=',L_LOPEZ
WRITE(JPULOUT,*) 'L_AROME=',L_AROME
WRITE(JPULOUT,*) 'L_TKE  =',L_TKE
WRITE(JPULOUT,*) 'L_CLOUD_FRACTI  =',L_CLOUD_FRACTI
WRITE(JPULOUT,*) 'L_3MT  =',L_3MT
WRITE(JPULOUT,*) 'L_3MT  =',L_PCMT
WRITE(JPULOUT,*) 'L_SCREEN  =',L_SCREEN

! check namelist settings
IF (L_LOPEZ.AND.L_AROME) THEN
  WRITE(JPULOUT,*) 'L_LOPEZ AND L_AROME CANNOT BE USED SIMULTANEOUSLY!'
  CALL ABOR1('BLEND: WRONG NAMELIST')
ENDIF
IF (L_NOCHKDAT) THEN
  WRITE(JPULOUT,*) &
   & 'L_NOCHKDAT=.TRUE., DIFFERENCES OF DATES BETWEEN FILES WILL BE SHOWN'
  WRITE(JPULOUT,*) &
   & 'BUT WON''T CAUSE A FATAL ERROR.'
ENDIF

! check if fields should be just copied from 2nd file
IF (ABS(Z_NSIGN) < ZSCAL*SPACING(Z_NSIGN)) THEN
  WRITE(JPULOUT,*) &
   & 'Z_NSIGN IS ZERO => FIELDS WILL BE JUST COPIED FROM SECOND FILE.'
  LLCOPY =.TRUE.
  IFIRST =2
  Z_NSIGN=1._JPRB  ! reset sign for further use
ELSE
  LLCOPY =.FALSE.
  IFIRST =1
ENDIF

!-----------------------------------------------------------------------------

!*       1.  Opening the Arpege/Aladin files - various checks
!            ------------------------------------------------

INIVER=IMAXLEV
ALLOCATE(ZVALH(0:IMAXLEV),ZVBH(0:IMAXLEV))

DO JF=IFIRST,JPFILES

  ! open file
  CLF =CLFNAME(JF)
  IMAX=1
  CALL FAITOU(IREP,IUL(JF),.TRUE.,CLF,'OLD',.FALSE.,.FALSE.,0,IMAX,&
   & IMAX,CLFRAME(JF))
  IF (IREP /= 0) THEN
    WRITE(JPULOUT,*) &
     & 'PROBLEM WITH OPENING ',TRIM(CLF),', ERROR CODE:',IREP
    CALL ABOR1('BLEND: PROBLEM OPENING A FILE')
  ENDIF

  ! read forecast start time and range
  CALL FADIES(IREP,IUL(JF),IDATEF(1,JF))
  IF (IREP /= 0) THEN
    WRITE(JPULOUT,*) &
     & 'CANNOT READ DATE FROM FILE ',TRIM(CLF),', ERROR CODE:',IREP
    CALL ABOR1('BLEND: PROBLEM READING DATE')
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

  ! check framework
  IF (JF == IFIRST) THEN
    ! get dimensioning from 1st opened file
    IINF=1
  ELSE
    ! check dimensioning against 1st opened file
    IINF=0
  ENDIF
  CALL ECHIEN(CLFRAME(JF),ITYPTR,LLMAP,ITRONC,INLATI,INXLON,INLOPA,&
   & ZSINLA,INIVER,ZREF,ZVALH,ZVBH,IINF,ZEPS,JPULOUT)
ENDDO

DEALLOCATE(ZVALH,ZVBH)

WRITE(JPULOUT,*) 'VALIDITY TIMES:'
DO JF=IFIRST,JPFILES
  WRITE(JPULOUT,*) CLVT(JF),' (FILE=',TRIM(CLFNAME(JF)),')'
ENDDO

DO JF=IFIRST+1,JPFILES
  IF ( CLVT(IFIRST) /= CLVT(JF) ) THEN
    IF (L_NOCHKDAT) THEN
      WRITE(JPULOUT,*) 'VALIDITY TIMES ARE NOT THE SAME.'
      WRITE(JPULOUT,*) 'HOPE YOU KNOW WHAT YOU ARE DOING!'
      EXIT
    ELSE
      CALL ABOR1('BLEND: DATES DO NOT MATCH')
    ENDIF
  ENDIF
ENDDO

!-----------------------------------------------------------------------------

!*       2.  Date correction & allocations
!            -----------------------------

! for final summation convert forecast start time and range
! to validity time (as in analysis)
IF ( ABS(Z_NSIGN - 1._JPRB) < ZSCAL*SPACING(Z_NSIGN) .AND. &
 & (.NOT.LLCOPY) ) THEN
  IDATEF( 8,3)=0
  IDATEF( 9,3)=1
  IDATEF(10,3)=0
  IDATEF(11,3)=0
  WRITE(JPULOUT,*) 'CORRECTED IDATEF: ',IDATEF(:,3)
  CALL FANDAR(IREP,IUL(3),IDATEF(1,3))
  IF (IREP /= 0) THEN
    CLF=CLFNAME(3)
    WRITE(JPULOUT,*) &
     & 'CANNOT CORRECT DATE IN FILE ',TRIM(CLF),', ERROR CODE:',IREP
    CALL ABOR1('BLEND: PROBLEM WRITING DATE')
  ENDIF
ENDIF

ISMAX =ITRONC
IMSMAX=ITYPTR
ALLOCATE(IISMAX(0:ISMAX),IISNAX(0:IMSMAX))
CALL ELLIPS(ISMAX,IMSMAX,IISNAX,IISMAX)
ISPEC2G=0
DO J=0,IMSMAX
  ISPEC2G=ISPEC2G+4*(IISNAX(J)+1)
ENDDO
DEALLOCATE(IISMAX,IISNAX)
ALLOCATE(ZSPEC1(ISPEC2G),ZSPEC2(ISPEC2G),ZSPEC3(ISPEC2G))

IGPTOTG=INLATI*INXLON
ALLOCATE(ZGP1(IGPTOTG),ZGP2(IGPTOTG),ZGP3(IGPTOTG))

!-----------------------------------------------------------------------------

!*       3.  Read/write fields and combine them
!            ----------------------------------

IF (L_HYDRO) THEN

  YLFA(1)%CLPREF='SURF'
  YLFA(1)%CLSUFF='PRESSION'

  YLFA(2)%CLPREF='S'
  YLFA(2)%CLSUFF='WIND.U.PHYS'

  YLFA(3)%CLPREF='S'
  YLFA(3)%CLSUFF='WIND.V.PHYS'

  YLFA(4)%CLPREF='S'
  YLFA(4)%CLSUFF='TEMPERATURE'

  CALL BLEND_FIELD(4)

ENDIF

IF (L_NH) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='PRESS.DEPART'

  YLFA(2)%CLPREF='S'
  YLFA(2)%CLSUFF='VERTIC.DIVER'

  CALL BLEND_FIELD(2)

ENDIF

IF (L_Q) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='HUMI.SPECIFI'

  CALL BLEND_FIELD(1)

ENDIF

IF (L_LOPEZ) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='LIQUID_WATER'

  YLFA(2)%CLPREF='S'
  YLFA(2)%CLSUFF='SOLID_WATER'

  YLFA(3)%CLPREF='S'
  YLFA(3)%CLSUFF='RAIN'

  YLFA(4)%CLPREF='S'
  YLFA(4)%CLSUFF='SNOW'

  CALL BLEND_FIELD(4)

ENDIF

IF (L_AROME) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='LIQUID_WATER'

  YLFA(2)%CLPREF='S'
  YLFA(2)%CLSUFF='SOLID_WATER'

  YLFA(3)%CLPREF='S'
  YLFA(3)%CLSUFF='RAIN'

  YLFA(4)%CLPREF='S'
  YLFA(4)%CLSUFF='SNOW'

  YLFA(5)%CLPREF='S'
  YLFA(5)%CLSUFF='GRAUPEL'

  CALL BLEND_FIELD(5)

ENDIF

IF (L_TKE) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='TKE'

  CALL BLEND_FIELD(1)

ENDIF

IF (L_CLOUD_FRACTI) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='CLOUD_FRACTI'

  CALL BLEND_FIELD(1)

ENDIF

IF (L_3MT) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='DD_MESH_FRAC'

  YLFA(2)%CLPREF='S'
  YLFA(2)%CLSUFF='DD_OMEGA'

  YLFA(3)%CLPREF='S'
  YLFA(3)%CLSUFF='UD_MESH_FRAC'

  YLFA(4)%CLPREF='S'
  YLFA(4)%CLSUFF='UD_OMEGA'

  YLFA(5)%CLPREF='S'
  YLFA(5)%CLSUFF='PSHI_CONV_CL'

  CALL BLEND_FIELD(5)

ENDIF

IF (L_PCMT) THEN

  YLFA(1)%CLPREF='S'
  YLFA(1)%CLSUFF='QL_CONV'

  YLFA(2)%CLPREF='S'
  YLFA(2)%CLSUFF='QI_CONV'

  YLFA(3)%CLPREF='S'
  YLFA(3)%CLSUFF='QR_CONV'

  YLFA(4)%CLPREF='S'
  YLFA(4)%CLSUFF='QS_CONV'

  YLFA(5)%CLPREF='S'
  YLFA(5)%CLSUFF='UD_OMEGA'

  YLFA(6)%CLPREF='S'
  YLFA(6)%CLSUFF='UD_MESH_FRAC'

  CALL BLEND_FIELD(6)

ENDIF

IF (L_SCREEN) THEN
  YLFA(1)%CLPREF='CLS'
  YLFA(1)%CLSUFF='TEMPERATURE'

  YLFA(2)%CLPREF='CLS'
  YLFA(2)%CLSUFF='HUMI.RELATIVE'

  CALL BLEND_FIELD(2)
ENDIF

!-----------------------------------------------------------------------------

!*       4.  Close all files / Deallocate
!            ----------------------------

DO JF=IFIRST,JPFILES
  CALL FAIRME(IREP,IUL(JF),'KEEP')
ENDDO

DEALLOCATE(ZGP1,ZGP2,ZGP3)
DEALLOCATE(ZSPEC1,ZSPEC2,ZSPEC3)

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLEND',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

CONTAINS

! Private subroutines/functions
! -----------------------------

SUBROUTINE BLEND_FIELD(KFLD)

INTEGER(KIND=JPIM), INTENT(IN) :: KFLD

INTEGER(KIND=JPIM) :: ILEV1,ILEV2,IPUILB
INTEGER(KIND=JPIM) :: JFLD,JLEV

LOGICAL :: LLEXIS,LLCOSP

CHARACTER(LEN=16) :: CLRECN

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLEND:BLEND_FIELD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

LOOP_FIELDS: DO JFLD=1,KFLD

  IF (YLFA(JFLD)%CLPREF=='S') THEN
    ILEV1=1
    ILEV2=INIVER
  ELSE
    ILEV1=0
    ILEV2=0
  ENDIF
  LOOP_LEVELS: DO JLEV=ILEV1,ILEV2

    ! determine record name
    IF (JLEV == 0) THEN
      WRITE(CLRECN,'(2A)') &
       & TRIM(YLFA(JFLD)%CLPREF),TRIM(YLFA(JFLD)%CLSUFF)
    ELSE
      WRITE(CLRECN,'(A,I3.3,A)') 'S',JLEV,TRIM(YLFA(JFLD)%CLSUFF)
    ENDIF
    IF (LLCOPY) THEN
      WRITE(JPULOUT,*) 'COPYING FIELD: ',TRIM(CLRECN)
    ELSE
      WRITE(JPULOUT,*) 'BLENDING FIELD: ',TRIM(CLRECN)
    ENDIF

    ! determine target data type (spectral/gridpoint) and packing
    CALL FANION(IREP,IUL(3),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
     & LLEXIS,LLCOSP,INGRIB,INBITS,ISTRON,IPUILB)
    CLF=CLFNAME(3)
    IF ((IREP /= 0.OR.(.NOT.LLEXIS)) .AND. LLCOPY) THEN
      CALL FANION(IREP,IUL(2),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
       & LLEXIS,LLCOSP,INGRIB,INBITS,ISTRON,IPUILB)
      CLF=CLFNAME(2)
    ENDIF
    IF (IREP /= 0) THEN
      WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' INFO FROM ', &
       & TRIM(CLF),', ERROR CODE:',IREP
      CALL ABOR1('BLEND: PROBLEM READING A FILE')
    ELSEIF (.NOT.LLEXIS) THEN
      WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' INFO FROM ', &
       & TRIM(CLF),', RECORD IS MISSING!'
      CALL ABOR1('BLEND: MISSING RECORD')
    ENDIF

    ! initialize fields to zero
    IF (LLCOSP) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,ISPEC2G
        ZSPEC1(J)=0._JPRB
        ZSPEC2(J)=0._JPRB
        ZSPEC3(J)=0._JPRB
      ENDDO
!$OMP END PARALLEL DO
    ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,IGPTOTG
        ZGP1(J)=0._JPRB
        ZGP2(J)=0._JPRB
        ZGP3(J)=0._JPRB
      ENDDO
!$OMP END PARALLEL DO
    ENDIF

    ! read 1st field if needed
    IF (.NOT.LLCOPY) THEN
      IF (LLCOSP) THEN
        CALL FACILE(IREP,IUL(1),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
         & ZSPEC1,LLCOSP)
      ELSE
        CALL FACILE(IREP,IUL(1),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
         & ZGP1,LLCOSP)
      ENDIF
      IF (IREP /= 0) THEN
        CLF=CLFNAME(1)
        WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' FROM ', &
         & TRIM(CLF),', ERROR CODE:',IREP
        CALL ABOR1('BLEND: PROBLEM READING A FILE')
      ENDIF
    ENDIF

    ! read 2nd field
    IF (LLCOSP) THEN
      CALL FACILE(IREP,IUL(2),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
       & ZSPEC2,LLCOSP)
    ELSE
      CALL FACILE(IREP,IUL(2),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
       & ZGP2,LLCOSP)
    ENDIF
    IF (IREP /= 0) THEN
      CLF=CLFNAME(2)
      WRITE(JPULOUT,*) 'CANNOT READ ',TRIM(CLRECN),' FROM ', &
       & TRIM(CLF),', ERROR CODE:',IREP
      CALL ABOR1('BLEND: PROBLEM READING A FILE')
    ENDIF

    ! blend or copy fields (when LLCOPY is true, 1st field is zero
    ! and Z_NSIGN is reset to one)
    IF (LLCOSP) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,ISPEC2G
        ZSPEC3(J)=ZSPEC2(J)
      ENDDO
!$OMP END PARALLEL DO
    ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
      DO J=1,IGPTOTG
        ZGP3(J)=ZGP2(J)
      ENDDO
!$OMP END PARALLEL DO
    ENDIF

    ! transfer packing info
    CALL FAGOTE(IREP,IUL(3),INGRIB,INBITS,INBITS,ISTRON,IPUILA,IDMOPL)

    ! (re)write output record
    IF (LLCOSP) THEN
      CALL FAIENC(IREP,IUL(3),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
       & ZSPEC3,LLCOSP)
    ELSE
      CALL FAIENC(IREP,IUL(3),YLFA(JFLD)%CLPREF,JLEV,YLFA(JFLD)%CLSUFF, &
       & ZGP3,LLCOSP)
    ENDIF
    IF (IREP /= 0) THEN
      CLF=CLFNAME(3)
      WRITE(JPULOUT,*) 'CANNOT WRITE ',TRIM(CLRECN),' TO ', &
       & TRIM(CLF),', ERROR CODE:',IREP
      CALL ABOR1('BLEND: PROBLEM WRITING A FILE')
    ENDIF

  ENDDO LOOP_LEVELS
ENDDO LOOP_FIELDS

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLEND:BLEND_FIELD',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

END SUBROUTINE BLEND_FIELD

END PROGRAM BLEND
