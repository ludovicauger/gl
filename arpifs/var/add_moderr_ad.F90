SUBROUTINE ADD_MODERR_AD(YDGEOMETRY,YDFIELDS,YDSPERR,YDGPERR,KSTEP)

!     Purpose.
!     --------
!       Adjoint of adding model error as an increment.

!     Author.
!     -------
!       Y.Tremolet

!     Modifications.
!     --------------
!        Original : 05-Jul-2006
!
!      O. Marsden   August 2016 Remove use of SPA3, replace YDGFL & YDGMV by YDFIELDS argument and use YDFIELDS%YRSPEC 
!                               instead of SPA3
!     ------------------------------------------------------------------

USE GEOMETRY_MOD        , ONLY : GEOMETRY
USE FIELDS_MOD          , ONLY : FIELDS
USE PARKIND1            , ONLY : JPIM, JPRB
USE YOMHOOK             , ONLY : LHOOK, DR_HOOK
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD
USE SPECTRAL_FIELDS_MOD , ONLY : ASSIGNMENT(=), SPECTRAL_FIELD
USE YOMMODERR    , ONLY : NTYPE_MODERR, MSTEPERR, MERRSP3, MERRSP2, MERRGFL,&
 & MERRGMV, MERRGMVS, NORDER_MODERR, NSTEP_MODERR, FSTEPERR

IMPLICIT NONE

TYPE(GEOMETRY)       ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)         ,INTENT(INOUT) :: YDFIELDS
TYPE(SPECTRAL_FIELD) ,INTENT(INOUT) :: YDSPERR(:)
TYPE(GRIDPOINT_FIELD),INTENT(INOUT) :: YDGPERR(:)
INTEGER(KIND=JPIM)   ,INTENT(IN)    :: KSTEP
INTEGER(KIND=JPIM) :: JJ,JF,JL,JB,JG,ILEN,II,JORDER
REAL(KIND=JPRB) :: ZZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADD_MODERR_AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDGMV=>YDFIELDS%YRGMV, YDGFL=>YDFIELDS%YRGFL, YDSP=>YDFIELDS%YRSPEC)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS)

IF (NTYPE_MODERR/=2) CALL ABOR1('ADD_MODERR_AD: Error NTYPE_MODERR')

IF (MSTEPERR(KSTEP)>0) THEN

! Periodic forcing
  IF (NORDER_MODERR>0) THEN
    DO JORDER=2*NORDER_MODERR,1,-1
      II=MSTEPERR(KSTEP)+JORDER*NSTEP_MODERR
      ZZ=FSTEPERR(KSTEP,JORDER)

      DO JF=1,YDSPERR(II)%NS3D
        JG=MERRSP3(JF)
        DO JJ=1,NSPEC2
          DO JL=1,NFLEVL
            YDSPERR(II)%SP3D(JL,JJ,JF) = YDSPERR(II)%SP3D(JL,JJ,JF) &
                                     & + ZZ * YDSP%SP3D(JL,JJ,JG)
          ENDDO
        ENDDO
      ENDDO

      DO JF=1,YDSPERR(II)%NS2D
        JG=MERRSP2(JF)
        DO JJ=1,NSPEC2
          YDSPERR(II)%SP2D(JJ,JF) = YDSPERR(II)%SP2D(JJ,JF) + ZZ * YDSP%SP2D(JJ,JG)
        ENDDO
      ENDDO

      DO JB=1,NGPBLKS
        ILEN=MIN(NPROMA, NGPTOT-(JB-1)*NPROMA)

        DO JF=1,YDGPERR(II)%NG3D
          IF (MERRGMV(JF)>0) THEN
            JG=MERRGMV(JF)
            DO JL=1,NFLEVG
              DO JJ=1,ILEN
                YDGPERR(II)%GP3D(JJ,JL,JF,JB) = YDGPERR(II)%GP3D(JJ,JL,JF,JB) &
                                            & + ZZ * GMV(JJ,JL,JG,JB)
              ENDDO
            ENDDO
          ELSEIF (MERRGFL(JF)>0) THEN
            JG=MERRGFL(JF)
            DO JL=1,NFLEVG
              DO JJ=1,ILEN
                YDGPERR(II)%GP3D(JJ,JL,JF,JB) = YDGPERR(II)%GP3D(JJ,JL,JF,JB) &
                                            & + ZZ * GFL(JJ,JL,JG,JB)
              ENDDO
            ENDDO
          ELSE
            CALL ABOR1('ADD_MODERR_TL: Field not found in GMV or GFL')
          ENDIF
        ENDDO

        DO JF=1,YDGPERR(II)%NG2D
          IF (MERRGMVS(JF)>0) THEN
            JG=MERRGMVS(JF)
            DO JJ=1,ILEN
              YDGPERR(II)%GP2D(JJ,JF,JB) = YDGPERR(II)%GP2D(JJ,JF,JB)  &
                                       & + ZZ * GMVS(JJ,JG,JB)
            ENDDO
          ELSE
            CALL ABOR1('ADD_MODERR_TL: Field not found in GMVS')
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  II=MSTEPERR(KSTEP)

! Spectral fields
  DO JF=1,YDSPERR(II)%NS3D
    JG=MERRSP3(JF)
    DO JJ=1,NSPEC2
      DO JL=1,NFLEVL
        YDSPERR(II)%SP3D(JL,JJ,JF) = YDSPERR(II)%SP3D(JL,JJ,JF) + YDSP%SP3D(JL,JJ,JG)
      ENDDO
    ENDDO
  ENDDO

  DO JF=1,YDSPERR(II)%NS2D
    JG=MERRSP2(JF)
    DO JJ=1,NSPEC2
      YDSPERR(II)%SP2D(JJ,JF) = YDSPERR(II)%SP2D(JJ,JF) + YDSP%SP2D(JJ,JG)
    ENDDO
  ENDDO

! Gridpoint fields
  DO JB=1,NGPBLKS
    ILEN=MIN(NPROMA, NGPTOT-(JB-1)*NPROMA)

    DO JF=1,YDGPERR(II)%NG3D
      IF (MERRGMV(JF)>0) THEN
        JG=MERRGMV(JF)
        DO JL=1,NFLEVG
          DO JJ=1,ILEN
            YDGPERR(II)%GP3D(JJ,JL,JF,JB)=YDGPERR(II)%GP3D(JJ,JL,JF,JB)+GMV(JJ,JL,JG,JB)
          ENDDO
        ENDDO
      ELSEIF (MERRGFL(JF)>0) THEN
        JG=MERRGFL(JF)
        DO JL=1,NFLEVG
          DO JJ=1,ILEN
            YDGPERR(II)%GP3D(JJ,JL,JF,JB)=YDGPERR(II)%GP3D(JJ,JL,JF,JB)+GFL(JJ,JL,JG,JB)
          ENDDO
        ENDDO
      ELSE
        CALL ABOR1('ADD_MODERR_AD: Field not found in GMV or GFL')
      ENDIF
    ENDDO

    DO JF=1,YDGPERR(II)%NG2D
      IF (MERRGMVS(JF)>0) THEN
        JG=MERRGMVS(JF)
        DO JJ=1,ILEN
          YDGPERR(II)%GP2D(JJ,JF,JB) = YDGPERR(II)%GP2D(JJ,JF,JB) + GMVS(JJ,JG,JB)
        ENDDO
      ELSE
        CALL ABOR1('ADD_MODERR_AD: Field not found in GMVS')
      ENDIF
    ENDDO
  ENDDO

ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ADD_MODERR_AD',1,ZHOOK_HANDLE)
END SUBROUTINE ADD_MODERR_AD
