SUBROUTINE RAD1COBE(KCURPO,KSERIES,KSATID,KSUBTYPE,&
      &KDATOB,PLASAT,KSSIOB,KFOV,&
      &PTSAT,PHUSAT,PTSSAT,PRED) 

! ROUTINE.
! --------
!    RAD1COBE

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE BIAS AND SDEV FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO "ROBSAR ARRAY" FOR LATER USE BY ANALYSIS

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

USE YOMOBA   , ONLY : ROBSAR
USE YOMCMHDR , ONLY : NCMFHL   ,NCMHLN   ,NCMBLN   ,NCMNLV  ,&
  &NCM1BCP13A,NCM1BCP14A,NCM1BCP15A,NCM1BCP16A
USE YOMCMBDY , ONLY : NCMFBL   ,NCMPPP   ,NCMTORB ,&
            &NCMFOE   ,NCMOER   ,NCMRBLN  ,NCMTORB
USE YOMDIMO  , ONLY : NLSAT    ,NPNAV    ,NMXTCH  ,NPNSSV
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMTVRAD , ONLY : MNSERIES  ,MNSATID   ,MNSUBTYPE ,&
                      &MKSERIES  ,MKSATID   ,MKSUBTYPE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCURPO

INTEGER_M, INTENT(IN)  :: KSERIES,KSATID,KSUBTYPE,KFOV,KSSIOB,KDATOB
REAL_B,    INTENT(IN)  :: PTSSAT, PLASAT
REAL_B,    INTENT(IN)  :: PTSAT(NLSAT), PHUSAT(NLSAT)
REAL_B :: PAV(NLSAT,NPNAV,1), PSSV(NPNSSV,1)
REAL_B :: PBIAS(NMXTCH),PSDEV(NMXTCH),DUMMY1D(110),PRED(8,1)
INTEGER_M :: KCH(NMXTCH)

INTEGER_M, PARAMETER :: JPKZ = KIND(PSDEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IBLN, IC, IFAIL, IFOV, IL, ILEV, ILSAT,&
             &IMXCH, IND, INLV, INN, IPOS, J, JNLV, K, &
             &KSCPOS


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

!     2.0 Load biases and obs err. into ROBSAR
!     ----------------------------------------
INLV = INTREA(ROBSAR(KCURPO+NCMNLV))
IPOS = KCURPO + INTREA(ROBSAR(KCURPO+NCMHLN))
IBLN = INTREA(ROBSAR(KCURPO+NCMBLN))

DO JNLV = 1,INLV                  !loop over all body entries (20ir/4mw)
  ILEV = IPOS+(JNLV-1)*IBLN       !start position for body
  IND = AINT(ROBSAR(ILEV+NCMPPP)) !chan # from body

  IF(KSSIOB == 0)THEN !HIRS

    DO INN = 1,20
!     PBIAS(INN)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
      IF(INN == 12)THEN
        PSDEV(INN)=4.0_JPRB
      ELSE
        PSDEV(INN)=_ONE_
      ENDIF
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMOER) = PSDEV(INN)
        ROBSAR(ILEV+NCMFOE) = PSDEV(INN)
        ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 1)THEN !MSU

    DO INN = 1,4
!     PBIAS(INN+20)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
      IF(INN > 1)THEN
        PSDEV(INN+20)=_HALF_
      ELSE
        PSDEV(INN+20)=10.0_JPRB
      ENDIF
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMOER) = PSDEV(INN+20)
        ROBSAR(ILEV+NCMFOE) = PSDEV(INN+20)
        ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN+20)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 2)THEN !SSU

    DO INN = 1,3
!       PBIAS(INN+24)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
        PSDEV(INN+24)=_TWO_
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMOER) = PSDEV(INN+24)
        ROBSAR(ILEV+NCMFOE) = PSDEV(INN+24)
        ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN+24)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 3)THEN !AMSU-A

    DO INN = 1,15
!     PBIAS(INN+27)=_ZERO_  !**WARNING** BIAS CORRECTION DISABLED  
      IF(INN >= 5.AND.INN <= 12)THEN
        PSDEV(INN+27)=_HALF_
      ELSEIF(INN >= 13.AND.INN <= 14)THEN
        PSDEV(INN+27)=_TWO_
      ELSE
        PSDEV(INN+27)=30.0_JPRB
      ENDIF
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMOER) = PSDEV(INN+27)
        ROBSAR(ILEV+NCMFOE) = PSDEV(INN+27)
        ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN+27)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == 4)THEN !AMSU-B

    DO INN = 1,5
!     PBIAS(INN+42)=_ZERO_   !**WARNING** BIAS CORRECTION DISABLED
      PSDEV(INN+42)=10.0_JPRB
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMOER) = PSDEV(INN+42)
        ROBSAR(ILEV+NCMFOE) = PSDEV(INN+42)*_TWO_
        ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN+42)
      ENDIF
    ENDDO

  ELSEIF(KSSIOB == JPSMETSND)THEN ! Meteosat Sounder 

    DO INN = 1,2
      PSDEV(INN) = 4.0_JPRB
      IF(INN == IND) THEN !chan # eq chan # from body
        ROBSAR(ILEV+NCMOER) = PSDEV(INN)
        ROBSAR(ILEV+NCMFOE) = PSDEV(INN)
        ROBSAR(ILEV+NCMFBL+NCMRBLN+NCMTORB)=PBIAS(INN)
      ENDIF
    ENDDO

  ENDIF

ENDDO

RETURN
END SUBROUTINE RAD1COBE



