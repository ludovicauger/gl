SUBROUTINE FIRST(YDSETINFO)

!**** SUBROUTINE FIRST - CONTROL FIRST GUESS CHECK DECISIONS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        CONTROL FIRST GUESS CHECK DECISIONS


!*    METHOD
!     ------

!        FIRST GUESS CHECK IS PERFORMED DIFFERENTLY FOR WIND OBSERVATIONS
!     AND FOR ALL THE OTHER OBSERVED VARIABLES. OBSERVATION TYPES ARE
!     TREATED SOMEWHAT DIFFERENTLY INSIDE THE SUBROUTINES FGWND AND FGCHK.

!*    EXTERNALS
!     ---------

!        FGWND  - FIRST GUESS CHECK FOR U/V/U10/V10M
!        FGCHK  - FIRST GUESS CHECK FOR Z/PS/DZ/T/T2M/Q/RH/RH2M

!**   MODIFICATIONS
!     -------------
!     Sean Healy     041027: BgQC for GPSRO  
!     Niels Bormann  041223: BgQC for limb radiances  
!     Richard Engelen 20-Jun-06: BgQC for GHG variables
!     Sean Healy     23-Aug-06: Reintroduced FGCHECK for GPSRO (VARNO%BEND_ANGLE)
!     David Tan      070302: BgQC for Aeolus HLoS (Doppler wind lidar)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE PARDIMO  , ONLY : JPNUMV
USE YOMLUN   , ONLY : NULOUT
USE YOMVNMB  , ONLY : NVNUMB
USE YOMSCC   , ONLY : LSCDPR
USE YOMDB
USE VARNO_MODULE, ONLY : VARNO
USE OBSOP_SETS, ONLY : TYPE_SET_INFO

IMPLICIT NONE

TYPE(TYPE_SET_INFO),INTENT(IN) :: YDSETINFO

INTEGER(KIND=JPIM) :: IVRBLS(JPNUMV)

INTEGER(KIND=JPIM) :: ICMVNM,&
 & ILEV, IOBTYP, JNLV, JOBS, JV, IGRP

LOGICAL :: LLNOTFND
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fgchk.intfb.h"
#include "fgwnd.intfb.h"

#include "fcobs.func.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

IF (LHOOK) CALL DR_HOOK('FIRST',0,ZHOOK_HANDLE)

IF(LSCDPR) WRITE(NULOUT,'(''     FIRST GUESS CHECK '')')

!*          1.1   OBSERVATION TYPE
IOBTYP  = YDSETINFO%OBSTYPE
IGRP    = YDSETINFO%GROUP
LLNOTFND = .FALSE.
IVRBLS(:) = 0
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE SET, REPORT BY REPORT
!                 -----------------------------------

OBS_LOOP: DO JOBS = 1,YDSETINFO%LNSET


!*          2.1   LOOP OVER THE REPORT

  DAT_LOOP: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
    ILEV = JNLV

!*          2.2   WHICH VARIABLE

    ICMVNM = ROBODY(ILEV,MDBVNM)
!*
!     ------------------------------------------------------------------

!        3.       F.G. CHECK FOR DIFFERENT VARIABLES
!                 ----------------------------------

!*          3.1   FIRST GUESS CHECK FOR U/V, U10M/V10M AND AMBIG U/V
!                 - BOTH COMPONENTS ARE CHECKED AT THE SAME TIME

    IF(ICMVNM == VARNO%U .OR. ICMVNM == VARNO%U10M .OR.&
       & ICMVNM == VARNO%SCATU) THEN  
      CALL FGWND(YDSETINFO,JOBS,ILEV)
    ELSEIF(ICMVNM == VARNO%V .OR. ICMVNM == VARNO%V10M .OR.&
       & ICMVNM == VARNO%SCATV) THEN  
      CONTINUE
!*
!           3.2   FIRST GUESS CHECK FOR Z/PS/DZ/T/T2M/Q/RH/RH2M/RAD/
!                                       GPSRO/LRA/GHG/APD/RFL
!                                       /APD/HLoS/RAO/RFA/ODA/DOW/LBS

    ELSEIF(ANY(ICMVNM ==&
       & (/VARNO%Z,VARNO%PS,VARNO%DZ,VARNO%T&
       & ,VARNO%T2M,VARNO%Q,VARNO%RH,VARNO%RH2M&
       & ,VARNO%RAWBT,VARNO%O3LAY,VARNO%PWC,VARNO%REFL,VARNO%APDSS,VARNO%BEND_ANGLE,VARNO%LOS&
       & ,VARNO%AEROD,VARNO%LIMB_RADIANCE,VARNO%CHEM1,VARNO%CHEM3,VARNO%CHEM4&
       & ,VARNO%CHEM5,VARNO%COD,VARNO%RAO,VARNO%OD,VARNO%RFLTNC&
       & ,VARNO%DOPP,VARNO%GHG1,VARNO%GHG2,VARNO%LNPRC,VARNO%LIBKSC/))) THEN  

      CALL FGCHK(JOBS,ILEV,IGRP)
!*
!           3.3   VARIABLE MISSING FROM FIRST GUESS CHECK

    ELSE
      DO JV = 1, JPNUMV
        IF(NVNUMB(JV) == ICMVNM) THEN
          IVRBLS(JV) = 1
          LLNOTFND = .TRUE.
        ENDIF
      ENDDO
    ENDIF
!*
!     ------------------------------------------------------------------

!        4.       CLOSE THE LOOP ...
!                 ------------------

!*          4.1   ... OVER THE REPORT

  ENDDO DAT_LOOP

!*          4.2   ... OVER THE CMA

ENDDO OBS_LOOP

!*          4.3   PRINT LIST OF VARIABLES MISSING FROM F.G. CHECK

!IF(LLNOTFND) THEN
!  WRITE(NULOUT,*) ' IN FIRST: NO BGQC FOR VARIABLES: '
!  DO JV = 1, JPNUMV
!    IF(IVRBLS(JV) /= 0) WRITE(NULOUT,*) '       - ', NVNUMB(JV)
!  ENDDO
!ENDIF
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------
IF (LHOOK) CALL DR_HOOK('FIRST',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE FIRST
