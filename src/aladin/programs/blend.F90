PROGRAM BLEND

! Purpose :
! -------
!   *BLEND*  - program for blending two aladin files

! Interface :
! ---------
!        *MAIN PROGRAM* *BLEND*

! Externals :
! ---------
!   FALIMU
!   FAITOU
!   FADIES
!   FANDAR
!   FACILE
!   FAIENC
!   FAIRME
!   ECHIEN 
!   UPDCAL
!   ABOR1
!   POSNAM
!   ELLIPS

! Method :
! ------
! Before running this program copy fnam1 onto fname3!
! On output fname3 will contain the linear combination fnam1+z_nsign*fnam2
! for all 3D model fields (spectral and gridpoint) and surface pressure

! Reference :
! ---------

! Author :
! ------
!   ??-??-2000 LACE Team  *Aladin Project*

! Modifications :
! -------------
!     C. Fischer 29-Apr-2005 - include Lopez microphysics fields
!     O. Spaniel 04-Nov-2007 - removing of severe breaks of coding norms 
!     R. El Khatib 17-Jun-2009 Replace parameters by allocatable arrays + cleanings
!     K. Yessad (Jan 2010): externalisation of group EGGX in XRD/IFSAUX
! End Modifications
!-----------------------------------------------------------------------------

USE PARKIND1   , ONLY : JPIM     ,JPRB
USE YOMHOOK    , ONLY : LHOOK    ,DR_HOOK
USE YOMCST     , ONLY : RDAY     ,RPI      ,RA

!-----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: JPFILES=3      ! Number of FA files to read
INTEGER(KIND=JPIM), PARAMETER :: JPLENFNAME=14  ! Max.length of a FA filename
INTEGER(KIND=JPIM), PARAMETER :: JPLENFRAME=16  ! length of a FA file frame
INTEGER(KIND=JPIM), PARAMETER :: JPULOUT=6      ! Output logical unit number
INTEGER(KIND=JPIM), PARAMETER :: JPULNAM=4      ! Namelist logical unit number

INTEGER(KIND=JPIM), PARAMETER :: JPXGEO=18      ! FA software parameters
INTEGER(KIND=JPIM), PARAMETER :: JPXPAH=8       ! FA software parameters 
INTEGER(KIND=JPIM), PARAMETER :: JPLENDATE=11   ! FA software parameters

INTEGER(KIND=JPIM) :: ISSSS,IUSSSS,ISHOUR,INC,IUDATE
INTEGER(KIND=JPIM) :: IA,IM,ID,IH,J,JF,IDAY,IMONTH,IYEAR,ILMO(12)
INTEGER(KIND=JPIM) :: IREP,IMAX,IINF,IRDAY
INTEGER(KIND=JPIM) :: INLATI,INXLON,INIVER,ITRONC,JLEV,ITYPTR
INTEGER(KIND=JPIM) :: IUL(JPFILES)
INTEGER(KIND=JPIM) :: IDATEFILE(JPLENDATE,JPFILES), IDATEF(JPLENDATE)
INTEGER(KIND=JPIM) :: INLOPA(JPXPAH)
INTEGER(KIND=JPIM) :: IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON,IGPTOTG,ISPEC2G
INTEGER(KIND=JPIM) :: ISMAX,IMSMAX

INTEGER(KIND=JPIM), ALLOCATABLE :: IISMAX(:), IISNAX(:)

REAL(KIND=JPRB) :: ZREF,ZVT(JPFILES),ZSCAL,ZEPS
REAL(KIND=JPRB) :: ZSINLA(JPXGEO)
REAL(KIND=JPRB) :: Z_NSIGN

REAL(KIND=JPRB), ALLOCATABLE :: ZVALH(:),ZVBH(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP1(:),ZGP2(:),ZGP3(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPEC1(:),ZSPEC2(:),ZSPEC3(:)

CHARACTER(LEN=JPLENFRAME) :: CLFRAME(JPFILES)
CHARACTER(LEN=JPLENFNAME) :: CLFNAME(JPFILES), CLF
CHARACTER(LEN=JPLENFNAME) :: CL_FNAME1,CL_FNAME2,CL_FNAME3

LOGICAL :: LLMAP,L_SPEC_HYDRO,L_SPEC_NH,L_Q,L_Q_SPEC,LAROME,L_TKE,LOPEZ,L_NOCHKDAT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

NAMELIST/NAMBLEND/ CL_FNAME1,CL_FNAME2,CL_FNAME3,Z_NSIGN,L_SPEC_HYDRO,L_SPEC_NH,L_Q,L_Q_SPEC, &
                 & LOPEZ,LAROME,L_TKE,L_NOCHKDAT

!-----------------------------------------------------------------------------

INTERFACE
#include "echien.h"
#include "sucst_ifsaux.h"
END INTERFACE

#include "abor1.intfb.h"
#include "updcal.intfb.h"
#include "posnam.intfb.h"

#include "fcttim.h"

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLEND',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

!        0.  Defaults and namelist initialization
!            ------------------------------------

DO JF=1,JPFILES
  IUL(JF)=10+JF
  WRITE(CLFRAME(JF),'(''CADRE_LECTURE'',I3.3)') JF
  WRITE(CLFNAME(JF),'(''FA_FILENAME'',I3.3)') JF
ENDDO

ISHOUR=3600
ZSCAL=100.
ZEPS=1.E-6_JPRB

CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)

!CALL SUCST() ! Still needed for at least RPI RA and RDAY.
! However these variables are used only to check the files frames with a threshold
! => instead of getting into trouble calling SUCST, RPI RA and RDAY are hard-coded
! later a low-level module should setup and initialize these variables.
RPI=2.0_JPRB*ASIN(1.0_JPRB)
!RCORIOI=1._JPRB ! This program is not yet supposed to run on an exoplanet ;-)
!RPLRADI=1._JPRB ! This program is not yet supposed to run on an exoplanet ;-)
RA=6371229._JPRB
IRDAY=ISHOUR*24
RDAY=REAL(IRDAY) !needed for fcttim :-(

! ky: SUCST_IFSAUX is required to compute XRPI and XRA used in ECHIEN;
! I am not sure that the above RA and RPI are still necessary.
CALL SUCST_IFSAUX

CL_FNAME1=''
CL_FNAME2=''
CL_FNAME3=''
Z_NSIGN=0._JPRB
L_SPEC_HYDRO=.TRUE.
L_SPEC_NH=.FALSE.
L_Q=.TRUE.
L_Q_SPEC=.TRUE.
LOPEZ=.FALSE.
LAROME=.FALSE.
L_TKE=.FALSE.
L_NOCHKDAT=.FALSE.

! reading namelist (file names and nsign to have adding or subtracting)
CALL POSNAM(JPULNAM,'NAMBLEND')
READ(JPULNAM,NAMBLEND)

IF (L_NOCHKDAT) THEN
  WRITE(JPULOUT,*) "L_NOCHKDAT=.TRUE., DIFFERENCES OF DATES BETWEEN FILES WILL BE &
 & SHOWN BUT WON'T CAUSE A FATAL ERROR"
ENDIF

!-----------------------------------------------------------------------------

!*       1.  Opening the Arpege/Aladin files - various checks
!            ------------------------------------------------

CLFNAME(1)=CL_FNAME1 !Better change the namelist variable
CLFNAME(2)=CL_FNAME2 !Better change the namelist variable
CLFNAME(3)=CL_FNAME3 !Better change the namelist variable

INIVER=IMAXLEV
ALLOCATE(ZVALH(0:IMAXLEV),ZVBH(0:IMAXLEV))

DO JF=1,JPFILES
! Open file
  IMAX=1
  CALL FAITOU(IREP,IUL(JF),.TRUE.,CLFNAME(JF),'OLD',.FALSE.,.FALSE.,0,IMAX,&
   & IMAX,CLFRAME(JF))
  IF (IREP/=0) THEN
    CLF=CLFNAME(JF)
    WRITE(JPULOUT,*) 'PROBLEM WITH OPENING ',CLF,' ERROR CODE:',IREP
    CALL ABOR1('BLEND : PROBLEM OPENING A FILE')
  ENDIF
! Check date
  CALL FADIES(IREP,IUL(JF),IDATEFILE(1,JF))
  IF (IREP/=0) THEN
    WRITE(JPULOUT,*) 'PROBLEM WITH THE DATE IN FILE',CLF,' ERROR CODE:',IREP
    CALL ABOR1('BLEND : PROBLEM IN DATE')
  ENDIF
  ISSSS=IDATEFILE(7,JF)*ISHOUR+IDATEFILE(4,JF)*ISHOUR+IDATEFILE(5,JF)*60
  IUSSSS=MOD(ISSSS,IRDAY)
  INC=INT(REAL(ISSSS,JPRB)/RDAY)
  IF (INC /= 0) THEN
    CALL UPDCAL(IDATEFILE(3,JF),IDATEFILE(2,JF),IDATEFILE(1,JF),INC,IDAY,&
     & IMONTH,IYEAR,ILMO,JPULOUT)
!   overwrite the date:
    IDATEFILE(3,JF)=IDAY
    IDATEFILE(2,JF)=IMONTH
    IDATEFILE(1,JF)=IYEAR
  ENDIF
  IUDATE=IDATEFILE(1,JF)*10000+IDATEFILE(2,JF)*100+IDATEFILE(3,JF)
  ID=NDD(IUDATE)
  IM=NMM(IUDATE)
  IA=NCCAA(IUDATE)
  ZVT(JF)=RTIME(IA,IM,ID,IUSSSS,RDAY)
! Check framework
  IF (JF == 1) THEN
!   Get dimensionnings from file #1
    IINF=1
  ELSE
!   Check dimensionnings against file #1
    IINF=0
  ENDIF
  CALL ECHIEN(CLFRAME(JF),ITYPTR,LLMAP,ITRONC,INLATI,INXLON,INLOPA,&
   & ZSINLA,INIVER,ZREF,ZVALH,ZVBH,IINF,ZEPS,JPULOUT)
ENDDO

DEALLOCATE(ZVALH,ZVBH)


WRITE(JPULOUT,*) 'VALIDITY TIMES:'
WRITE(JPULOUT,*) (ZVT(JF),JF=1,JPFILES)

IF ( ABS(ZVT(1)-ZVT(2)) >= ZSCAL*SPACING(ZVT(1)) .OR. &
  &  ABS(ZVT(1)-ZVT(3)) >= ZSCAL*SPACING(ZVT(1)) ) THEN
  IF (L_NOCHKDAT) THEN
    WRITE(JPULOUT,*) &
     & 'VALIDITY TIMES ARE NOT THE SAME. HOPE YOU KNOW WHAT YOU ARE DOING !'
  ELSE
    CALL ABOR1('BLEND : DATES DO NOT MATCH')
  ENDIF
ENDIF
!-----------------------------------------------------------------------------

!*       2.  Date correction & allocations
!            -----------------------------

! correct date/hours and cadre ("analysis")

ID=NDD(IUDATE)
IM=NMM(IUDATE)
IA=NCCAA(IUDATE)
IH=MOD(NCTH(ISSSS),24)

IDATEF(1)=IA            ! year
IDATEF(2)=IM            ! month
IDATEF(3)=ID            ! day
IDATEF(4)=IH            ! hour
IDATEF(5)=0             ! minute
IDATEF(6) = 1
IDATEF(7) = 0           ! forecast range
IDATEF(8) = 0
IDATEF(9) = 1
IDATEF(10) = 0
IDATEF(11) = 0

WRITE(*,*) 'CORRECTED DATE: ',IDATEF

! correct only for final summation (NSIGN = 1)

IF (Z_NSIGN == 1) CALL FANDAR(IREP,IUL(JPFILES),IDATEF)

ISMAX=ITRONC
IMSMAX=ITYPTR
ALLOCATE(IISMAX(0:ISMAX),IISNAX(0:IMSMAX))
CALL ELLIPS(ISMAX,IMSMAX,IISNAX,IISMAX)
ISPEC2G=0
DO J=0,IMSMAX
  ISPEC2G=ISPEC2G+4*(IISNAX(J)+1)
ENDDO
DEALLOCATE(IISMAX,IISNAX)
ALLOCATE(ZSPEC1(ISPEC2G),ZSPEC2(ISPEC2G),ZSPEC3(ISPEC2G))
DO J=1,ISPEC2G
  ZSPEC1(J)=0._JPRB
  ZSPEC2(J)=0._JPRB
  ZSPEC3(J)=0._JPRB
ENDDO  

IGPTOTG=INLATI*INXLON
ALLOCATE(ZGP1(IGPTOTG),ZGP2(IGPTOTG),ZGP3(IGPTOTG))
DO J=1,IGPTOTG
  ZGP1(J)=0._JPRB
  ZGP2(J)=0._JPRB
  ZGP3(J)=0._JPRB
ENDDO

!-----------------------------------------------------------------------------

!*       3.  Read/write fields and combine them
!            ----------------------------------

IF (L_SPEC_HYDRO) THEN

!*       3.1. Surface pressure (2D spectral field)

CALL facile(IREP,11,'SURF',0,'PRESSION',ZSPEC1,.TRUE.)

IF (IREP/=0) THEN

  write(*,*) 'jlev=',jlev
  write(*,*) 'pb in reading Ps from 11, IREP= ',IREP
  stop

ENDIF

CALL facile(IREP,12,'SURF',0,'PRESSION',ZSPEC2,.TRUE.)

IF (IREP/=0) THEN

  write(*,*) 'jlev=',jlev
  write(*,*) 'pb in reading Ps from 12, IREP= ',IREP
  stop

ENDIF

DO j=1,ISPEC2G

  zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

ENDDO

CALL faienc(IREP,13,'SURF',0,'PRESSION',zspec3,.TRUE.)

IF (IREP/=0) THEN

  write(*,*) 'jlev=',jlev
  write(*,*) 'pb in writing Ps to 13, IREP= ',IREP
  stop

ENDIF

!*       3.2. Classical hydrostatic 3D spectral fields

DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'WIND.U.PHYS',ZSPEC1,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.U.PHYS from 11, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,12,'S',jlev,'WIND.U.PHYS',ZSPEC2,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.U.PHYS from 12, IREP= ',IREP
    stop

  ENDIF

  DO j=1,ISPEC2G

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'WIND.U.PHYS',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing WIND.U.PHYS to 13, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,11,'S',jlev,'WIND.V.PHYS',ZSPEC1,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.V.PHYS from 11, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,12,'S',jlev,'WIND.V.PHYS',ZSPEC2,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading WIND.V.PHYS from 12, IREP= ',IREP
    stop

  ENDIF

  DO j=1,ISPEC2G

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'WIND.V.PHYS',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing WIND.V.PHYS to 13, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,11,'S',jlev,'TEMPERATURE',ZSPEC1,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TEMPERATURE from 11, IREP= ',IREP
    stop

  ENDIF

  CALL facile(IREP,12,'S',jlev,'TEMPERATURE',ZSPEC2,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TEMPERATURE from 12, IREP= ',IREP
    stop

  ENDIF

  DO j=1,ISPEC2G

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'TEMPERATURE',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing TEMPERATURE to 13, IREP= ',IREP
    stop

  ENDIF
ENDDO

ENDIF ! End of test on hydrostatic spectral fields


IF (L_SPEC_NH)  THEN
        
LOOP_PRESS_DEPART : DO jlev=1,iniver   

  CALL facile(IREP,11,'S',jlev,'PRESS.DEPART',ZSPEC1,.TRUE.) 

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading PRESS.DEPART, IREP= ',IREP
    write(*,*) 'we guess there is no PRESS.DEPART in the file and put a null field into zgp1'
    
  ENDIF

  CALL facile(IREP,12,'S',jlev,'PRESS.DEPART',ZSPEC2,.TRUE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading PRESS.DEPART from 12, IREP= ',IREP
    write(*,*) 'we guess there is no PRESS.DEPART in the file and stop searching for it'
    EXIT LOOP_PRESS_DEPART


  ENDIF

  DO j=1,ISPEC2G

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'PRESS.DEPART',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing PRESS.DEPART to 13, IREP= ',IREP
    stop

  ENDIF
  
ENDDO LOOP_PRESS_DEPART

LOOP_VERTIC_DIVER : DO jlev=1,iniver   

  CALL facile(IREP,11,'S',jlev,'VERTIC.DIVER',ZSPEC1,.TRUE.) 

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading VERTIC.DIVER, IREP= ',IREP
    write(*,*) 'we guess there is no VERTIC.DIVER in the file and put a null field into zgp1'
    
  ENDIF

  CALL facile(IREP,12,'S',jlev,'VERTIC.DIVER',ZSPEC2,.TRUE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading VERTIC.DIVER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no VERTIC.DIVER in the file and stop searching for it'
    EXIT LOOP_VERTIC_DIVER


  ENDIF

  DO j=1,ISPEC2G

    zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'VERTIC.DIVER',zspec3,.TRUE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing VERTIC.DIVER to 13, IREP= ',IREP
    stop

  ENDIF
  
ENDDO LOOP_VERTIC_DIVER

       

ENDIF ! End of test on non-hydrostatic spectral fields

!*       3.3.  HUMI.SPECIFI 

IF (L_Q) THEN



LOOP_HUMI_SPECIFI : DO jlev=1,iniver  

  IF (L_Q_SPEC) THEN

    CALL facile(IREP,11,'S',jlev,'HUMI.SPECIFI',ZSPEC1,.TRUE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 11, IREP= ',IREP
      stop

    ENDIF

    CALL facile(IREP,12,'S',jlev,'HUMI.SPECIFI',ZSPEC2,.TRUE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 12, IREP= ',IREP
      stop

    ENDIF

    DO j=1,ISPEC2G

      zspec3(j)=zspec1(j)+Z_NSIGN*zspec2(j)

    ENDDO

    CALL faienc(IREP,13,'S',jlev,'HUMI.SPECIFI',zspec3,.TRUE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in writing HUMI.SPECIFI to 13, IREP= ',IREP
      stop

    ENDIF

  ELSE 

    CALL facile(IREP,11,'S',jlev,'HUMI.SPECIFI',ZGP1,.FALSE.) 

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 11, IREP= ',IREP
      stop

    ENDIF

    CALL facile(IREP,12,'S',jlev,'HUMI.SPECIFI',ZGP2,.FALSE.)

    IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in reading HUMI.SPECIFI from 12, IREP= ',IREP
      stop

    ENDIF

    DO j=1,IGPTOTG

      zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

    ENDDO

    CALL faienc(IREP,13,'S',jlev,'HUMI.SPECIFI',zgp3,.FALSE.)

    IF (IREP/=0) THEN

      write(*,*) 'jlev=',jlev
      write(*,*) 'pb in writing HUMI.SPECIFI to 13, IREP= ',IREP
      stop

    ENDIF
  ENDIF
ENDDO LOOP_HUMI_SPECIFI

        
ENDIF ! End of test on HUMI.SPECIFI 


        

IF (LOPEZ) THEN

!*       3.3. Gridpoint 3D microphysical fields (Aladin/Lopez)

LOOP_LIQUID_WATER : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'LIQUID_WATER',ZGP1,.FALSE.)
  
  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading LIQUID_WATER from 11, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'LIQUID_WATER',ZGP2,.FALSE.)
  
  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading LIQUID_WATER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and stop searching for it'
    EXIT LOOP_LIQUID_WATER

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'LIQUID_WATER',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing LIQUID_WATER to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_LIQUID_WATER

LOOP_SOLID_WATER : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'SOLID_WATER',ZGP1,.FALSE.)
  
  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SOLID_WATER from 11, IREP= ',IREP
    write(*,*) 'we guess there is no SOLID_WATER in the file and put a null field into zgp1'

  ENDIF
  CALL facile(IREP,12,'S',jlev,'SOLID_WATER',ZGP2,.FALSE.)
      
  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SOLID_WATER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no SOLID_WATER in the file and stop searching for it'
    EXIT LOOP_SOLID_WATER

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO
  
  CALL faienc(IREP,13,'S',jlev,'SOLID_WATER',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing SOLID_WATER to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_SOLID_WATER

LOOP_RAIN : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'RAIN',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 11, IREP= ',IREP
    write(*,*) 'we guess there is no RAIN in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'RAIN',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 12, IREP= ',IREP
    write(*,*) 'we guess there is no RAIN in the file and stop searching for it'
    EXIT LOOP_RAIN

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'RAIN',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing RAIN to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_RAIN

LOOP_SNOW : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'SNOW',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 11, IREP= ',IREP
    write(*,*) 'we guess there is no SNOW in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'SNOW',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 12, IREP= ',IREP
    write(*,*) 'we guess there is no SNOW in the file and stop searching for it'
    EXIT LOOP_SNOW

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'SNOW',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing SNOW to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_SNOW

ENDIF ! End of test on Lopez microphysical fields


IF (LAROME) THEN

!*       3.3. Gridpoint 3D microphysical fields (Arome)

LOOP_LIQUID_WATER_AROME : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'LIQUID_WATER',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading LIQUID_WATER from 11, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'LIQUID_WATER',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading LIQUID_WATER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and stop searching for it'
    EXIT LOOP_LIQUID_WATER_AROME

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'LIQUID_WATER',ZGP3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing LIQUID_WATER to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_LIQUID_WATER_AROME

LOOP_SOLID_WATER_AROME : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'SOLID_WATER',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SOLID_WATER from 11, IREP= ',IREP
    write(*,*) 'we guess there is no SOLID_WATER in the file and put a null field into zgp1'

  ENDIF
  CALL facile(IREP,12,'S',jlev,'SOLID_WATER',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SOLID_WATER from 12, IREP= ',IREP
    write(*,*) 'we guess there is no SOLID_WATER in the file and stop searching for it'
    EXIT LOOP_SOLID_WATER_AROME

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'SOLID_WATER',ZGP3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing SOLID_WATER to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_SOLID_WATER_AROME

LOOP_RAIN_AROME : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'RAIN',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 11, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'RAIN',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading RAIN from 12, IREP= ',IREP
    write(*,*) 'we guess there is no RAIN in the file and stop searching for it'
    EXIT LOOP_RAIN_AROME

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'RAIN',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing RAIN to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_RAIN_AROME

LOOP_SNOW_AROME : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'SNOW',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 11, IREP= ',IREP
    write(*,*) 'we guess there is no LIQUID_WATER in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'SNOW',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading SNOW from 12, IREP= ',IREP
    write(*,*) 'we guess there is no SNOW in the file and stop searching for it'
    EXIT LOOP_SNOW_AROME

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'SNOW',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing SNOW to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_SNOW_AROME


LOOP_GRAUPEL : DO jlev=1,iniver

  CALL facile(IREP,11,'S',jlev,'GRAUPEL',ZGP1,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading GRAUPEL from 11, IREP= ',IREP
    write(*,*) 'we guess there is no GRAUPEL in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'GRAUPEL',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading GRAUPEL from 12, IREP= ',IREP
    write(*,*) 'we guess there is no GRAUPEL in the file and stop searching for it'
    EXIT LOOP_GRAUPEL

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'GRAUPEL',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing GRAUPEL to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_GRAUPEL

ENDIF ! End of test on arome microphysical fields



!*       3.3. Other Gridpoint 3D fields  (TKE)

IF (L_TKE) THEN

LOOP_TKE : DO jlev=1,iniver  

  CALL facile(IREP,11,'S',jlev,'TKE',ZGP1,.FALSE.) 

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TKE from 11, IREP= ',IREP
    write(*,*) 'we guess there is no TKE in the file and put a null field into zgp1'

  ENDIF

  CALL facile(IREP,12,'S',jlev,'TKE',ZGP2,.FALSE.)

  IF ((IREP/=0).AND.(Z_NSIGN/=0._JPRB)) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in reading TKE from 12, IREP= ',IREP
    write(*,*) 'we guess there is no TKE in the file and stop searching for it'
    EXIT LOOP_TKE

  ENDIF

  DO j=1,IGPTOTG

    zgp3(j)=zgp1(j)+Z_NSIGN*zgp2(j)

  ENDDO

  CALL faienc(IREP,13,'S',jlev,'TKE',zgp3,.FALSE.)

  IF (IREP/=0) THEN

    write(*,*) 'jlev=',jlev
    write(*,*) 'pb in writing TKE to 13, IREP= ',IREP
    stop

  ENDIF

ENDDO LOOP_TKE
ENDIF

!-----------------------------------------------------------------------------

!*       4.  Close all files / Deallocate
!            ----------------------------

DO JF=1,JPFILES
  CALL FAIRME(IREP,IUL(JF),'KEEP')
ENDDO

DEALLOCATE(ZGP1,ZGP2,ZGP3)
DEALLOCATE(ZSPEC1,ZSPEC2,ZSPEC3)

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('BLEND',1,ZHOOK_HANDLE)
END PROGRAM BLEND
