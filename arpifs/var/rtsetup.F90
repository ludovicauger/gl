SUBROUTINE RTSETUP(LDOOPS)

!**** *RTSETUP* - SET UPS FOR TOVS RAD. TRANSFER CODE

!     PURPOSE.
!     -------
!     SET UP CONSTANTS FOR TOVS RADIATIVE TRANSFER CODE
!     1) READS IN REGRESSION COEFFICIENTS FOR EXTRAPOLATION TO 000.1 mb
!     2) RETURNS F00.M00. PRESSURE LEVEL INFORMATION
!     3) SETS UP DUMMY CLOUD AND EMISSIVITY PARAMETERS

!**   INTERFACE.
!**   ---------
!**   *CALL* * RTSETUP*  (FROM SURAD)

!**   EXTERNALS
!     ---------
!        RTTVI   - READ TOVS COEFFICIENTS (RT-CODE)

!     AUTHOR: TONY MCNALLY
!     DATE  : 91-11-30

!     MODIFICATIONS
!     -------------
!     G Kelly        : 031123 - Allow for rttov 8                               
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     N Bormann      : 060217 - METOP (except IASI)
!     A Collard      : 061109 - Add IASI.  Allow setup of a subset of channels
!     C O'Dell       : 150107 - Multiple Sensors for 1D-Var
!     A Geer         : 140408 - Multiple sensors for 4D-Var
!     N Bormann      : 070808 - RTTOV9
!     V Guidard      : 070223 - Add IASI (after A Collard)
!     N Bormann      : 081002 - Attempt to remove awful hardcoding of max channel numbers
!     V Guidard   02-Mar-2010 - Clean up AIRS neural network
!     N Bormann      : 110308 - Add ntoplevels option (see rttov_ec)
!     P Marguinaud   : 071112 - Fix access to unallocated array
!     N Bormann      : 110720 - Update IFS/RTTOV interface
!     W. Bell     20-Nov-2011 - Enable cloudy IR calculations 
!     Tony Mc        : 101011 - Add CRIS
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     K. Yessad (July 2014): Move some variables.
!     C. Lupu   (Nov 2014)   Updates to sensors and platform lists from rttov_consts
!     A. Geer     14-May-2015 - Pre-OOPS cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE SATS_MIX , ONLY : NLSAT, LPARTIAL_COEF_FILES
USE YOMCT0   , ONLY : LALLOPR, LSCREEN
USE YOMDIMO  , ONLY : NMXTCH, NPNAV, NPTNAV, NMXTCHU      
USE YOMLUN   , ONLY : NULERR, NULOUT, NULRAD
USE YOMSATS  , ONLY : NVALCHAN, RADPRE, SATGRP_TABLE, &
 & M__NUMAIRSCHANS, M__NUMIASICHANS, M__NUMCRISCHANS, &
 & M__MAXIASICHANS
USE RTTOV_CONST  , ONLY :INST_ID_AIRS, INST_ID_IASI, INST_ID_CRIS
USE YOEPHY   , ONLY : YREPHY
USE YOMMP0   , ONLY : NPROC, MYPROC, NPRINTLEV
USE YOM_YGFL , ONLY : YGFL, JPGHG
USE YOMSTA   , ONLY : YRSTA
USE YOMEMIS  , ONLY : LUSE_TELSEM

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,OPTIONAL,INTENT(IN)      :: LDOOPS
REAL(KIND=JPRB), DIMENSION(NLSAT) :: ZLEVS
REAL(KIND=JPRB)    :: ZIFS_MODEL_TOP
INTEGER(KIND=JPIM) :: I,IPCH
INTEGER(KIND=JPIM), ALLOCATABLE :: INUMCHS(:)
INTEGER(KIND=JPIM) :: IU,IIU1,ISATGRP_DIM,IERROR
INTEGER(KIND=JPIM) :: IERR(SIZE(SATGRP_TABLE(:)))
LOGICAL, ALLOCATABLE :: LLCLOUD(:),LLAEROSOL(:)
LOGICAL :: LLP, LLOOPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "mwave_setup.intfb.h"
#include "onedvar_setup.intfb.h"
#include "rttvi.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RTSETUP',0,ZHOOK_HANDLE)
ASSOCIATE(NGHG=>YGFL%NGHG, &
 & LEMWAVE=>YREPHY%LEMWAVE, LERAIN=>YREPHY%LERAIN, &
 & STPRE=>YRSTA%STPRE)
!     ------------------------------------------------------------------

!*     1.  LOAD RT COEFFICIENTS

IERR = 0
IIU1=NULRAD

ISATGRP_DIM=SIZE(SATGRP_TABLE(:))
ALLOCATE(LLCLOUD(ISATGRP_DIM))
LLCLOUD=.FALSE.
ALLOCATE(LLAEROSOL(ISATGRP_DIM))
LLAEROSOL=.FALSE.

IF ( ANY(SATGRP_TABLE(:)%CLD_RTCALC_SCREEN ) .OR. &
 &   ANY(SATGRP_TABLE(:)%CLD_RTCALC_ASSIM  )  ) THEN
 NPNAV=8
ELSE     
 NPNAV=4
ENDIF

!IPNAV=NPNAV
!IF (NGHG > 0) IPNAV=NPNAV+JPGHG
!NPTNAV=IPNAV

NPNAV=3      ! T,Q,O3
IF (NGHG > 0) THEN
  NPTNAV=6+JPGHG
ELSE
  NPTNAV=6   ! T,Q,O3,CICE,CLQD,CFRAC
ENDIF

LLOOPS = .FALSE.
IF (PRESENT(LDOOPS)) LLOOPS = LDOOPS

IF(.NOT.LLOOPS)THEN
  ZIFS_MODEL_TOP = STPRE(1)
ELSE
  ZIFS_MODEL_TOP = 0.0_JPRB
ENDIF

! Restrict initialised channels for kilochannel sounders:
ALLOCATE(INUMCHS(ISATGRP_DIM))
INUMCHS(:)=0
IF (.NOT. LPARTIAL_COEF_FILES) THEN
  DO I=1,ISATGRP_DIM
    SELECT CASE (SATGRP_TABLE(I)%SENSOR)
     CASE (INST_ID_AIRS)
       INUMCHS(I) = M__NUMAIRSCHANS
     CASE (INST_ID_IASI)
       INUMCHS(I) = M__NUMIASICHANS
     CASE (INST_ID_CRIS)
       INUMCHS(I) = M__NUMCRISCHANS
    END SELECT
  ENDDO
ENDIF

CALL RTTVI(NPROC,MYPROC,IERR,                                               &
 & ISATGRP_DIM,NLSAT,NMXTCH,                                & 
 & SATGRP_TABLE(:)%RTCOEF_POS,SATGRP_TABLE(:)%RTSERIES,                     &
 & SATGRP_TABLE(:)%RTID,SATGRP_TABLE(:)%SENSOR, INUMCHS,                    &
 & NVALCHAN,ZIFS_MODEL_TOP,SATGRP_TABLE(:)%NTOPLEVELS,                      &
 & ZLEVS,LLAEROSOL,                                                         &
 & (SATGRP_TABLE(:)%CLD_RTCALC_SCREEN .AND. LSCREEN)                        &
 &  .OR.SATGRP_TABLE(:)%CLD_RTCALC_ASSIM,                                   &
 & LUSE_TELSEM)

IPCH=MAX(M__MAXIASICHANS,MAXVAL(INUMCHS(:)))
NMXTCHU=IPCH 
! what is going on in the lines above ?

IF (ANY(IERR /= 0)) THEN
  DO I=1,ISATGRP_DIM
    IF(IERR(I) /= 0)THEN
      WRITE(NULERR,*) ' RTTVI error for satid sensor:',&
       & SATGRP_TABLE(I)%bufrid,SATGRP_TABLE(I)%sensor 
      WRITE(NULERR,*) ' RTTVI IERR=',IERR(I)
    ENDIF
  ENDDO
  CALL ABOR1('RTSETUP: RTTVI PROBLEM')
ENDIF

IF(LLOOPS)THEN

  DEALLOCATE(INUMCHS)
  DEALLOCATE(LLAEROSOL)
  DEALLOCATE(LLCLOUD)

  IF(LHOOK)CALL DR_HOOK('RTSETUP',1,ZHOOK_HANDLE)
  RETURN

ENDIF

IF (LERAIN) THEN
   CALL ONEDVAR_SETUP (NPROC,MYPROC,IERROR,IIU1, &
               & ISATGRP_DIM, &
               & SATGRP_TABLE (:) % RTSERIES   , &
               & SATGRP_TABLE (:) % BUFRID     , &
               & SATGRP_TABLE (:) % RTID       , &
               & SATGRP_TABLE (:) % SENSOR     , &
               &                        INUMCHS, &
               & SATGRP_TABLE (:) % RTCOEF_POS)
   IERROR = 0
   IF (IERROR  /= 0) CALL ABOR1 ('RTSETUP: ONEDVAR_SETUP PROBLEM')
ENDIF

IF (LEMWAVE) THEN
   CALL MWAVE_SETUP (NPROC,MYPROC,IERROR,IIU1,ISATGRP_DIM,INUMCHS)
   IERROR = 0
   IF (IERROR  /= 0) CALL ABOR1 ('RTSETUP: MWAVE_SETUP PROBLEM')
   WRITE (NULOUT,*) 'RTSETUP: Done MWAVE_SETUP'
ENDIF

DEALLOCATE(INUMCHS)

!*     1.  Set number of levels and channels for ALLOCATE

IF(ALLOCATED(RADPRE))THEN
   IF(LHOOK)CALL DR_HOOK('RTSETUP',1,ZHOOK_HANDLE)
   RETURN
ENDIF

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
IF(LLP) WRITE(NULOUT,'('' RTSETUP ALLOCATION PRINTOUTS '')')

ALLOCATE(RADPRE(NLSAT))
IF(LLP)WRITE(IU,9) 'RADPRE   ',SIZE(RADPRE   ),SHAPE(RADPRE   )

CALL FLUSH(NULOUT)

!*     2.  ASSIGN STATEMENTS USING OUTPUT FROM RTTVI.F

RADPRE(1:NLSAT)=ZLEVS(1:NLSAT)


9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RTSETUP',1,ZHOOK_HANDLE)
END SUBROUTINE RTSETUP
