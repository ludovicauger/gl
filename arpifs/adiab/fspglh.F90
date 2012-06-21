SUBROUTINE FSPGLH(KM,KMLOC,KSL,KDGL,KFIELDS,PFIELD,&
 & KPTRVOR,KPTRDIV,KPTRU,KPTRV,KPTRSC,KPTRNSD,KFLDUV,KFLDSC,KFLDNSD,&
 & KFLDPTRUV,KFLDPTRSC)

!**** *FSPGLH* - Dynamics calculations in Fourier space

!     Purpose.
!     --------
!         Perform dynamics calculations in Fourier space, specifically in
!         Fourier space before transposition (where you have access to all
!         latitudes for a given zonal wave number M).

!**   Interface.
!     ----------
!        CALL FSPGLH(...)
!        Explicit arguments : 
!        -------------------- 
!        KM - zonal wavenumer
!        KMLOC - local zonal wavenumber
!!       KSL - first latitude for given KM
!        KDGL - number of Gaussian latitudes
!        KFIELDS - number of fields in PFIELD
!        PFIELD - fourier data
!        KPTRVOR - pointer to first vort.field in PFIELD
!        KPTRDIV - pointer to first div. field in PFIELD
!        KPTRU - pointer to first u field in PFIELD
!        KPTRV - pointer to first v field in PFIELD
!        KPTRSC  - pointer to first scalar field in PFIELD 
!        KPTRNSD  - pointer to first N.S der.  field in PFIELD
!        KFLDUV - number of u/v fields (also for vor. and div.)
!        KFLDSC - number of scalar fields
!        KFLDNSD - number of N.S der.  field
!        KFLDPTRUV - level list for U-V type fields
!        KFLDPTRSC - level list for scalar fields

!     Method.
!     -------
!       This routine is passed as an external to the transform package
!       when calling INV_TRANS. Inside the transform package the routine is 
!       invoked from routine FSPGL_INT. Tha argument list can thus not be
!       changed without a corrosponding change to this routine.
  
!     Externals.   None.
!     ----------
!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-26

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LRFRIC , NOPGMR ,NPRTRV
USE YOMDIM   , ONLY : NFLEVL
USE YOMLEG   , ONLY : R1MU2
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE YOMDYN   , ONLY : RKRF     ,TSTEP
USE YOMFHD   , ONLY : LFGPHD
USE YOMLUN   , ONLY : NULERR

IMPLICIT NONE

INTEGER_M  :: KM,KMLOC,KSL,KDGL,KFIELDS
INTEGER_M  :: KPTRVOR,KPTRDIV,KPTRU,KPTRV,KPTRSC,KPTRNSD,KFLDUV,KFLDSC,KFLDNSD
REAL_B,TARGET :: PFIELD(2*KFIELDS,0:KDGL+1)
INTEGER_M  :: KFLDPTRUV(KFLDUV),KFLDPTRSC(KFLDSC)

REAL_B :: ZSP(2,0:KDGL+1)
REAL_B :: ZCOS2,ZSIN2
INTEGER_M :: JGL,JLEV,IR,ILEV,ILEN

INTERFACE
#include "brptobl.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.1.1  RAYLEIGH FRICTION ON U ( FOR M=0 ONLY)

IF(LRFRIC .AND. LSLAG .AND. NCONF == 1) THEN
  IF(KM == 0) THEN
    DO JGL=KSL,KDGL-KSL+1
      ZCOS2 = R1MU2(JGL)*R1MU2(JGL)*R1MU2(JGL)*R1MU2(JGL)
      ZSIN2 = MIN(_ONE_,(_ONE_-R1MU2(JGL))/0.75_JPRB)
      DO JLEV=1,KFLDUV
        IR = KPTRU+2*JLEV-2
        ILEV = MYLEVS(KFLDPTRUV(JLEV))
        IF(PFIELD(IR,JGL) > _ZERO_ ) THEN
          PFIELD(IR,JGL) = PFIELD(IR,JGL)/(_ONE_+RKRF(ILEV)*ZSIN2*TSTEP)
        ELSE
          PFIELD(IR,JGL) = PFIELD(IR,JGL)/(_ONE_+RKRF(ILEV)*ZCOS2*TSTEP)
        ENDIF
      ENDDO
    ENDDO
  ENDIF
ENDIF

IF (NOPGMR == 4 .AND. LFGPHD) THEN
  IF(NFLEVL /= KFLDUV) THEN
    WRITE(NULERR,*)'FSPGLH: NFLEVL /= KFLDUV ',NFLEVL,KFLDUV
    CALL ABOR1('FSPGLH: NFLEVL /= KFLDUV')
  ENDIF

!  We broadcast the pressure field coefficients to all processors
!  within a B-set.

  IF(NPSP == 1) THEN
    ZSP(:,1:KDGL) = PFIELD(KPTRSC:KPTRSC+1,1:KDGL)
    ZSP(:,0) = _ZERO_
    ZSP(:,KDGL+1) = _ZERO_
  ENDIF
  IF(NPRTRV > 1) THEN
    ILEN = 2*(KDGL+2)
    CALL BRPTOBL(ILEN,ZSP)
  ENDIF
  CALL FGPHD(KFIELDS,KM,KDGL,KSL,PFIELD,ZSP,KPTRDIV,KPTRU,KPTRV,KPTRSC)
  IF(NPSP == 1) THEN
    PFIELD(KPTRSC:KPTRSC+1,1:KDGL) = ZSP(:,1:KDGL)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FSPGLH

