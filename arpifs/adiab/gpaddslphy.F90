SUBROUTINE GPADDSLPHY(YDGEOMETRY,LDLFSTEP,KST,KEND,PTMST, &
 & PSAVTEND,PGFLSLP,&
 & PSLB1U0,PSLB1V0,PSLB1T0,PSLB1GFL0)  
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSLPHY , ONLY : YRSLPHY
USE YOM_YGFL , ONLY : YGFL

!**** *GPADDSLPHY - add physics tendencies to RHS of semi-lagrangian buffers

!     Purpose. add physics tendencies to RHS 
!     -------- 

!**   Interface.
!     ----------
!        *CALL* *GPADDSLPHY(...)*

!        Explicit arguments : see CPG
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Nils Wedi  *ECMWF*

!     Modifications.
!     --------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
LOGICAL           ,INTENT(IN)    :: LDLFSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSAVTEND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YRSLPHY%NVTEND) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSLP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIMSLP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLB1U0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLB1V0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLB1T0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLB1GFL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLSA:YDGEOMETRY%YRDIMV%NFLEN, &
 & YGFL%NUMFLDS) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF, JGFL, IGFL 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPADDSLPHY',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIMSLP=>YGFL%NDIMSLP, NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & MT_SAVTEND=>YRSLPHY%MT_SAVTEND, MU_SAVTEND=>YRSLPHY%MU_SAVTEND, &
 & MV_SAVTEND=>YRSLPHY%MV_SAVTEND, NVTEND=>YRSLPHY%NVTEND)

!     ------------------------------------------------------------------

IF(.NOT.LDLFSTEP) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSLB1U0(JROF,JLEV)=PSLB1U0(JROF,JLEV)+PSAVTEND(JROF,JLEV,MU_SAVTEND)*PTMST
      PSLB1V0(JROF,JLEV)=PSLB1V0(JROF,JLEV)+PSAVTEND(JROF,JLEV,MV_SAVTEND)*PTMST
      PSLB1T0(JROF,JLEV)=PSLB1T0(JROF,JLEV)+PSAVTEND(JROF,JLEV,MT_SAVTEND)*PTMST
    ENDDO
  ENDDO

  DO JGFL=1,NUMFLDS

    ! IGFL should be consistent with what is done in LARCINB and SUSLB.
    ! For the time being: IGFL=JGFL (fields in interpolation buffer counted
    !  even if useless).
    IGFL=JGFL

    IF(YCOMP(JGFL)%LPHY) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PSLB1GFL0(JROF,JLEV,IGFL)=PSLB1GFL0(JROF,JLEV,IGFL)+ &
           & PGFLSLP(JROF,JLEV,YCOMP(JGFL)%MPSLP)*PTMST  
        ENDDO
      ENDDO
    ENDIF

  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPADDSLPHY',1,ZHOOK_HANDLE)
END SUBROUTINE GPADDSLPHY
