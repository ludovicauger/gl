SUBROUTINE SUOROG(PSPOR,LDORTRA)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2
USE YOMGEM   , ONLY : NBDYSZ
USE YOMCT0   , ONLY : LNHDYN   ,LELAM
USE YOMGC    , ONLY : OROG     ,OROGL    ,OROGM    ,OROGLL   ,&
            &OROGMM   ,OROGLM
USE YOMGC5   , ONLY : OROG5    ,OROG5L   ,OROG5M

#ifdef DOC

!**** *SUOROG*  - Routine to initialize the grid-point orography fields.

!     Purpose.
!     --------
!           Initialize the grid-point orography fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUOROG(.....)*

!        Explicit arguments :
!        --------------------
!          INPUT:
!            PSPOR   - spectral orography field
!            LDORTRA - T: write trajectory.

!        Implicit arguments :
!        --------------------
!        The grid-point fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SPEREESM/SPEREEDM
!        REESPESM/REESPEDM
!        SPEUVSM/SPEUVDM
!        EXTPOLB if shared memory.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        David Dent *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-05-19  following code in subroutine SUSPEC
!        Modified : 93-04-13  L.Labbe (Switch for trajectory or current
!                                      value of grid point orography)
!        Modified : 94-05-27  R. El Khatib (Initialize extensions)
!        Modified : 95-01-26  R. Bubnova   (Second order derivatives)
!        Modified : 95-06-06  L. Isaksen (Reordering of spectral arrays)
!        Modified : 98-02-11  R. El Khatib (Case LELAM)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option + cleanings.
!         - removal of LRPOLE in YOMCT0.
!         - removal of LLPOLE and code under LRPOLE, LLPOLE.
!         - removal of LLPOLE in 'CALL SPEREESM/DM', 'CALL SPEUVSM/DM'.
!         - correct extra-polar calculations (previously incorrect and
!           not valid for any value of NDGSUR) if SM mode, at least to
!           avoid the use of false or uninitialised values in NBDYSZ-do loops
!           memory transfers (in practical the extrapolar values of OROG..
!           arrays are currently not used elsewhere in the code, at least 
!           in cycle 19).

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     INPUT:
REAL_B :: PSPOR(NSPEC2)
LOGICAL LDORTRA

!     LOCAL:
REAL_B, ALLOCATABLE :: ZREEL(:), ZU(:), ZV(:), ZDIV(:), ZSWORK(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IXN, IXS, IYN, IYS, JGL, JGLSUR, JROF, JSE

!     LOCAL REAL SCALARS
REAL_B :: ZMUL, ZMULDE2, ZMULDER


!     ------------------------------------------------------------------

!*       1.    INITIALIZE GRIDPOINT OROGRAPHY.
!              -------------------------------

!*       1.1   PLANE GEOMETRY.

IF (LELAM) THEN
  CALL SUEOROG(PSPOR)
  RETURN
ENDIF

!*       1.2   SPHERICAL GEOMETRY.

!*       1.2.1   ALLOCATIONS.

ALLOCATE(ZREEL(NBDYSZ))
ALLOCATE(ZU(NBDYSZ))
ALLOCATE(ZV(NBDYSZ))
ALLOCATE(ZDIV(NSPEC2))
ALLOCATE(ZSWORK(NSPEC2))

!*       1.2.2   INITIALIZE GRIDPOINT OROGRAPHY

CALL SPEREE(1,1,PSPOR,ZREEL)
DO JROF=1,NBDYSZ
  IF(LDORTRA)THEN
    OROG5(JROF)= ZREEL(JROF)
  ELSE
    OROG(JROF) = ZREEL(JROF)
  ENDIF
ENDDO

!*       1.2.3   COMPUTE FIRST ORDER DERIVATIVES OF OROGRAPHY.

DO JSE=1,NSPEC2
  ZDIV(JSE)=_ZERO_
ENDDO

CALL SPEUV(ZDIV,PSPOR,ZU,ZV,1,1,2)

DO JROF =1,NBDYSZ
  IF(LDORTRA)THEN
    OROG5L(JROF) = ZU(JROF)
    OROG5M(JROF) = ZV(JROF)
  ELSE
    OROGL(JROF) = ZU(JROF)
    OROGM(JROF) = ZV(JROF)
  ENDIF
ENDDO

!*       1.2.4   COMPUTE SOME SECOND ORDER DERIVATIVES OF OROGRAPHY FOR NH.

IF(LNHDYN) THEN

  IF (LDORTRA) THEN
    CALL ABOR1(' SUOROG: LDORTRA UNAVAILABLE WITH LNHDYN=T')
  ENDIF

!       * orogll, oroglm.
  CALL REESPE(1,1,ZSWORK,ZU)
  CALL SPEUV(ZDIV,ZSWORK,ZU,ZREEL,1,1,2)

  DO JROF =1,NBDYSZ
    OROGLL(JROF) = ZU(JROF)
    OROGLM(JROF) = ZREEL(JROF)
  ENDDO

!       * orogmm:
  CALL REESPE(1,1,ZSWORK,ZV)
  CALL SPEUV(ZDIV,ZSWORK,ZU,ZV,1,1,2)
  DO JROF =1,NBDYSZ
    OROGMM(JROF) = ZV(JROF)
  ENDDO
ENDIF

!*       1.2.5   DEALLOCATIONS.

DEALLOCATE(ZREEL)
DEALLOCATE(ZU)
DEALLOCATE(ZV)
DEALLOCATE(ZDIV)
DEALLOCATE(ZSWORK)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUOROG


