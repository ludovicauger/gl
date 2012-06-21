SUBROUTINE RAD1COBE(KOBPNT,KSERIES,KSATID,KSUBTYPE,&
      &KDATOB,PLASAT,KSSIOB,KFOV,&
      &PTSAT,PHUSAT,PTSSAT,PRED) 

! ROUTINE.
! --------
!    RAD1COBE

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE BIAS AND SDEV FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO ODB FOR LATER USE BY ANALYSIS

! INPUT.
! ------
!    KSERIES/KSATID/KSUBTYPE descriptors                                       
!    PLASAT     - observation lattitude     
!    KSSIOB     - observation sensor indicator                     
!    KFOV       - observation field of view                        
!    PTSAT      - array of model temperature profile (K)
!    PHUSAT     - array of model humidity profile (Kg/Kg)
!    PTSSAT     - model surface skin temperature (K)

! OUTPUT.
! -------
!    NONE

! EXTERNALS.
! ----------
!    NONE

! AUTHOR.
! -------
! Tony McNally (may 98) 

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPSMETSND
USE YOMDIMO  , ONLY : NLSAT    ,NPNAV    ,NMXTCH   ,NPNSSV
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMTVRAD , ONLY : MNSERIES ,MNSATID  ,MNSUBTYPE,MKSERIES ,&
            &         MKSATID  ,MKSUBTYPE
USE YOMDB    , ONLY : MLNKH2B  ,ROBODY   ,MDBPPP   ,MDBTORB  ,&
            &         MDBFOE   ,MDBOER

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBPNT

INTEGER_M, INTENT(IN)  :: KSERIES,KSATID,KSUBTYPE,KFOV,KSSIOB,KDATOB
REAL_B,    INTENT(IN)  :: PTSSAT, PLASAT
REAL_B,    INTENT(IN)  :: PTSAT(NLSAT), PHUSAT(NLSAT)
REAL_B :: PAV(NLSAT,NPNAV,1), PSSV(NPNSSV,1)
REAL_B :: PBIAS(NMXTCH),PSDEV(NMXTCH),DUMMY1D(130),PRED(8,1)
INTEGER_M :: KCH(NMXTCH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IC, IFAIL, IFOV, IL, ILSAT,&
             &IMXCH, IND, INN, J, JBODY, K, KSCPOS
REAL_B ZRETUNE

#include "fcobs.h"

IMXCH=NMXTCH
DO IC=1,IMXCH
  KCH(IC)=IC
ENDDO
ILSAT=NLSAT
PAV(:,:,:)=_ZERO_
PSSV(:,:)=_ZERO_
PBIAS=_ZERO_
PRED(:,:)=_ZERO_
ZRETUNE=0.7_JPRB

!     0.0 Evaluate indices in available list associated with data type
!     ------------------------------------------------------------
DO I = 1, MNSERIES
  IF (MKSERIES(I) == KSERIES) EXIT
ENDDO
DO J = 1, MNSATID(I)
  IF (MKSATID(I,J) == KSATID) EXIT
ENDDO
DO K = 1, MNSUBTYPE(I)
  IF (MKSUBTYPE(I,K) == KSUBTYPE) EXIT
ENDDO

!     1.0 Compute bias from model input
!     ---------------------------------
!     (must simulate 1DVAR input to utilize GETBIAS routine)
DO IL=1,ILSAT
  PAV(IL,1,1)=PTSAT(IL)
  PAV(IL,2,1)=PHUSAT(IL)
ENDDO
PSSV(1,1)=PTSSAT
DUMMY1D(2)=KDATOB/10000
DUMMY1D(3)=(KDATOB-nint(DUMMY1D(2))*10000)/100
DUMMY1D(4)=mod( (KDATOB-nint(DUMMY1D(2))*10000) ,nint(DUMMY1D(3)*100) )
DUMMY1D(8)=PLASAT
DUMMY1D(13)=KFOV
IF(KSSIOB == 0) THEN !rescale FOV to get HIRS scan correction
  IFOV= MAX(2,KFOV)
  IFOV= MIN(55,KFOV)
  DUMMY1D(13)= 1+(IFOV-2)/3
ENDIF

CALL GETBIAS(I,J,K,KSCPOS,DUMMY1D,PAV,PSSV,IMXCH,KCH,PBIAS,PRED,IFAIL)

!     2.0 Load biases and obs err. into ODB
!     -------------------------------------

DO JBODY= MLNKH2B(KOBPNT),MLNKH2B(KOBPNT+1)-1  ! loop body entries (20ir/4mw)
  IND = NINT(ROBODY(JBODY,MDBPPP)) !chan # from body

  IF(KSSIOB == 0)THEN !HIRS

    DO INN = 1,20
!     PBIAS(INN)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
      IF(INN == 12)THEN
        PSDEV(INN)=_TWO_
      ELSE
        PSDEV(INN)=_ONE_
      ENDIF
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBOER) = PSDEV(INN)
        ROBODY(JBODY,MDBFOE) = PSDEV(INN)
        ROBODY(JBODY,MDBTORB)=PBIAS(INN)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 1)THEN !MSU

    DO INN = 1,4
!     PBIAS(INN+20)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
      IF(INN > 1)THEN
        PSDEV(INN+20)=_HALF_*ZRETUNE
      ELSE
        PSDEV(INN+20)=10.0_JPRB
      ENDIF
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBOER) = PSDEV(INN+20)
        ROBODY(JBODY,MDBFOE) = PSDEV(INN+20)
        ROBODY(JBODY,MDBTORB)=PBIAS(INN+20)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 2)THEN !SSU

    DO INN = 1,3
!       PBIAS(INN+24)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
        PSDEV(INN+24)=_TWO_*ZRETUNE
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBOER) = PSDEV(INN+24)
        ROBODY(JBODY,MDBFOE) = PSDEV(INN+24)
        ROBODY(JBODY,MDBTORB)=PBIAS(INN+24)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 3)THEN !AMSU-A

    DO INN = 1,15
!     PBIAS(INN+27)=_ZERO_  !**WARNING** BIAS CORRECTION DISABLED  
      IF(INN >= 5.AND.INN <= 11)THEN
        PSDEV(INN+27)=0.35_JPRB
      ELSEIF(INN == 12) THEN
        PSDEV(INN+27)=0.50_JPRB
      ELSEIF(INN == 13) THEN
        PSDEV(INN+27)=0.85_JPRB
      ELSEIF(INN == 14)THEN
        PSDEV(INN+27)=1.40_JPRB
      ELSE
        PSDEV(INN+27)=30.0_JPRB
      ENDIF
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBOER) = PSDEV(INN+27)
        ROBODY(JBODY,MDBFOE) = PSDEV(INN+27)
        ROBODY(JBODY,MDBTORB)=PBIAS(INN+27)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 4)THEN !AMSU-B

    DO INN = 1,5
!     PBIAS(INN+42)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
      PSDEV(INN+42)=10.0_JPRB
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBOER) = PSDEV(INN+42)
        ROBODY(JBODY,MDBFOE) = PSDEV(INN+42)*_TWO_
        ROBODY(JBODY,MDBTORB)=PBIAS(INN+42)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == JPSMETSND)THEN ! Meteosat Sounder 

    DO INN = 1,2
      PSDEV(INN) = _TWO_
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBODY(JBODY,MDBOER) = PSDEV(INN)
        ROBODY(JBODY,MDBFOE) = PSDEV(INN)
        ROBODY(JBODY,MDBTORB)=PBIAS(INN)
      ENDIF
    ENDDO

  ENDIF

ENDDO

RETURN
END SUBROUTINE RAD1COBE
