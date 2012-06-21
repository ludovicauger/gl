SUBROUTINE RAD1COBE(KOBS,KSATGRP,&
      &KDATOB,PLASAT,KSENSOR,KFOV,ZBOA,ZZEN,&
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
!    KSENSOR    - observation sensor indicator                     
!    KFOV       - observation field of view                        
!    ZBOA       - bearing_azimuth                                 
!    ZZEN       - zenith angle                                    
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
! MODIFICATIONS
! Xu Li          00/05/23 : Add the load of VTPR into ROBODY
! g kelly        01/05/15 : Add bearing_azimuth and zenith angle to getbias

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NLSAT    ,NPNAV    ,NMXTCH   ,NPNSSV
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMTVRAD , ONLY : SATGRP_TABLE,&
            & MSENSOR_HIRS, MSENSOR_MSU, MSENSOR_SSU,&
            & MSENSOR_AMSUA, MSENSOR_AMSUB, MSENSOR_METEOSAT,&
            & MSENSOR_VTPR1,MSENSOR_VTPR2,MSENSOR_CHANOFFL,&
	    & MSENSOR_AIRS
USE YOMCOSJO , ONLY : ROERR_RAD1C
USE YOMVNMB  , ONLY : NVNUMB
USE YOMDB

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KFOV,KSENSOR,KDATOB,KOBS,KSATGRP
REAL_B,    INTENT(IN)  :: PTSSAT, PLASAT,ZBOA,ZZEN
REAL_B,    INTENT(IN)  :: PTSAT(NLSAT), PHUSAT(NLSAT)
REAL_B :: PAV(NLSAT,NPNAV,1), PSSV(NPNSSV,1)
REAL_B :: PBIAS(NMXTCH),DUMMY1D(132),PRED(8,1)
INTEGER_M :: KCH(NMXTCH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IC, IFAIL, IFOV, IL, ILSAT, ICHOFF,&
             &IMXCH, ICHAN, JBODY, KSCPOS, &
             &IISERIES,IISATID,IISUBTYPE

#include "fcobs.h"

#include "openmp_obs.h"

IMXCH=NMXTCH
DO IC=1,IMXCH
  KCH(IC)=IC
ENDDO
ILSAT=NLSAT
PAV(:,:,:)=_ZERO_
PSSV(:,:)=_ZERO_
PBIAS=_ZERO_
PRED(:,:)=_ZERO_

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
DUMMY1D(131)=ZBOA
DUMMY1D(132)=ZZEN
IF(KSENSOR == MSENSOR_HIRS) THEN !rescale FOV to get HIRS scan correction
  IFOV= MAX(2,KFOV)
  IFOV= MIN(55,KFOV)
  DUMMY1D(13)= 1+(IFOV-2)/3
ENDIF

IISERIES  = SATGRP_TABLE(KSATGRP)%rtseries_ix
IISATID   = SATGRP_TABLE(KSATGRP)%rtid_ix
IISUBTYPE = SATGRP_TABLE(KSATGRP)%rtsubtype_ix

CALL GETBIAS(IISERIES,IISATID,IISUBTYPE,&
           & KSCPOS,DUMMY1D,PAV,PSSV,IMXCH,KCH,PBIAS,PRED,IFAIL)

!     2.0 Load biases and obs err. into ODB
!     -------------------------------------

IF(KSENSOR == MSENSOR_AIRS) THEN
    ICHOFF=MSENSOR_CHANOFFL(KSENSOR)
    DO JBODY= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1      ! loop body entries (20ir/4mw)
      IF(MOBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN  ! Found radiance datum
        ICHAN = NINT(ROBODY(JBODY,MDBPPP))         ! Chan number from body
        ROBODY(JBODY,MDBOER) = ICHAN*1.0_JPRB !ROERR_RAD1C(KSENSOR,ICHAN)! Obs error
        ROBODY(JBODY,MDBFOE) = 1.0_JPRB !ROERR_RAD1C(KSENSOR,ICHAN)      ! Final error
        ROBODY(JBODY,MDBTORB)= 0.00_JPRB !PBIAS(ICHAN+ICHOFF)            ! Bias estimate
      ENDIF
    ENDDO
 ELSE
    ICHOFF=MSENSOR_CHANOFFL(KSENSOR)
    DO JBODY= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1      ! loop body entries (20ir/4mw)
      IF(MOBODY(JBODY,MDBVNM) == NVNUMB(50)) THEN  ! Found radiance datum
        ICHAN = NINT(ROBODY(JBODY,MDBPPP))         ! Chan number from body
        ROBODY(JBODY,MDBOER) = ROERR_RAD1C(KSENSOR,ICHAN)   ! Obs error
        ROBODY(JBODY,MDBFOE) = ROERR_RAD1C(KSENSOR,ICHAN)   ! Final error
        ROBODY(JBODY,MDBTORB)= PBIAS(ICHAN+ICHOFF)          ! Bias estimate
      ENDIF
    ENDDO
ENDIF

RETURN
END SUBROUTINE RAD1COBE
