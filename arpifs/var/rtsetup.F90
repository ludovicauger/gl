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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE SATS_MIX , ONLY : LRTTOV_INTERPOL, NLSAT, LPARTIAL_COEF_FILES
USE YOMCT0   , ONLY : LALLOPR, LSCREEN
USE YOMDIMO  , ONLY : NMXTCH, NPNAV, NPTNAV, NMXTCHU      
USE YOMLUN   , ONLY : NULERR, NULOUT, NULRAD
USE YOMSATS  , ONLY : O3CLRT, NVALCHAN, RADPRE, SATGRP_TABLE, &
 & M__NumAIRSChans, M__NumIASIChans, M__NumCRISChans, &
 & M__MaxIASIChans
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
LLCLOUD=.False.
ALLOCATE(LLAEROSOL(ISATGRP_DIM))
LLAEROSOL=.False.

IF ( ANY(SATGRP_TABLE(:)%cld_rtcalc_screen ) .OR. &
 &   ANY(SATGRP_TABLE(:)%cld_rtcalc_assim  )  ) Then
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

LLOOPS = .false.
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
    SELECT CASE (SATGRP_TABLE(I)%sensor)
     CASE (INST_ID_AIRS)
       INUMCHS(I) = M__NumAIRSChans
     CASE (INST_ID_IASI)
       INUMCHS(I) = M__NumIASIChans
     CASE (INST_ID_CRIS)
       INUMCHS(I) = M__NumCRISChans
    END SELECT
  ENDDO
ENDIF

CALL RTTVI(NPROC,MYPROC,IERR,                                               &
 & ISATGRP_DIM,LRTTOV_INTERPOL,NLSAT,NMXTCH,                                & 
 & SATGRP_TABLE(:)%rtcoef_pos,SATGRP_TABLE(:)%rtseries,                     &
 & SATGRP_TABLE(:)%rtid,SATGRP_TABLE(:)%sensor, INUMCHS,                    &
 & NVALCHAN,ZIFS_MODEL_TOP,SATGRP_TABLE(:)%ntoplevels,                      &
 & ZLEVS,LLAEROSOL,                                                         &
 & (SATGRP_TABLE(:)%cld_rtcalc_screen .AND. LSCREEN)                        &
 &  .OR.SATGRP_TABLE(:)%cld_rtcalc_assim,                                   &
 & LUSE_TELSEM)

IPCH=MAX(M__MaxIASIChans,MAXVAL(INUMCHS(:)))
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
ALLOCATE(O3CLRT(NLSAT))
IF(LLP)WRITE(IU,9) 'O3CLRT   ',SIZE(O3CLRT   ),SHAPE(O3CLRT   )

!*     2.  ASSIGN STATEMENTS USING OUTPUT FROM RTTVI.F

RADPRE(1:NLSAT)=ZLEVS(1:NLSAT)

CALL FLUSH(NULOUT)

!*     3.  OTHER ASSIGN STATEMENTS *NOT* USING OUTPUT FROM RTTVI.F

! -- OZONE climatology for RT-model. (R.Saunders).
O3CLRT(1:NLSAT)=(/&
 & 0.969339E-05_JPRB,                                                         &
 & 0.969339E-05_JPRB, 0.100043E-04_JPRB, 0.101194E-04_JPRB, 0.101751E-04_JPRB,&
 & 0.102181E-04_JPRB, 0.102463E-04_JPRB, 0.102127E-04_JPRB, 0.102454E-04_JPRB,&
 & 0.101497E-04_JPRB, 0.935746E-05_JPRB, 0.809846E-05_JPRB, 0.672055E-05_JPRB,&
 & 0.519183E-05_JPRB, 0.372400E-05_JPRB, 0.258175E-05_JPRB, 0.172204E-05_JPRB,&
 & 0.119041E-05_JPRB, 0.845131E-06_JPRB, 0.649756E-06_JPRB, 0.526723E-06_JPRB,&
 & 0.412770E-06_JPRB, 0.303262E-06_JPRB, 0.210869E-06_JPRB, 0.156281E-06_JPRB,&
 & 0.123483E-06_JPRB, 0.107569E-06_JPRB, 0.100696E-06_JPRB, 0.959905E-07_JPRB,&
 & 0.916880E-07_JPRB, 0.891324E-07_JPRB, 0.846609E-07_JPRB, 0.811542E-07_JPRB,&
 & 0.778113E-07_JPRB, 0.757306E-07_JPRB, 0.711752E-07_JPRB, 0.663465E-07_JPRB,&
 & 0.616040E-07_JPRB, 0.567638E-07_JPRB, 0.521222E-07_JPRB, 0.479273E-07_JPRB,&
 & 0.443969E-07_JPRB, 0.419678E-07_JPRB, 0.409984E-07_JPRB /)  

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RTSETUP',1,ZHOOK_HANDLE)
END SUBROUTINE RTSETUP
