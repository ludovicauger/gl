!     #######################################################
      SUBROUTINE ARO_PUT_SIC(KI,PFIELD)
!     #######################################################
!
!    PURPOSE
!    -------
!    Take the SIC field from atmospheric model and
!    fills the XFSIC buffer in SURFEX
!
!
!**  METHOD
!    ------
!
!    EXTERNAL
!    --------
!
!
!    IMPLICIT ARGUMENTS
!    ------------------
!
!    REFERENCE
!    ---------
!
!
!    AUTHOR
!    ------
!       D.Lindstedt 20101124
!
!    MODIFICATIONS
!    -------------
!
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO,    ONLY : NPROMA, NKPROMA, NBLOCK, NBLOCKTOT, &
                                NINDX1, NINDX2, NGPTOT, NGPTOT_CAP
!
USE MODI_PACK_SAME_RANK
USE MODI_ABOR1_SFX
USE MODD_SURFEX_ARO, ONLY : YSURFEX_ARO_CUR, YSURFEX_ARO_ALL

!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER,             INTENT(IN)  :: KI      ! horizontal dim. of cover
REAL, DIMENSION(KI), INTENT(IN)  :: PFIELD  ! array containing the data field
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: IGPCOMP        ! DIM of array excepted upper E aladin zone
LOGICAL :: GSEA
!
!-------------------------------------------------------------------------------
!
!
IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
!
NBLOCKTOT = (IGPCOMP-1)/NPROMA + 1

DO NBLOCK = 1, NBLOCKTOT

  NINDX1=1+(NBLOCK-1)*NPROMA
  NINDX2=MIN(NBLOCK*NPROMA,IGPCOMP)
  NKPROMA=NINDX2-NINDX1+1

  YSURFEX_ARO_CUR => YSURFEX_ARO_ALL (NBLOCK)

  ! FLAG for SEA points
  GSEA = YSURFEX_ARO_CUR%U%NSIZE_SEA > 0

  IF ( SIZE(YSURFEX_ARO_CUR%U%NR_SEA) /= YSURFEX_ARO_CUR%U%NSIZE_SEA ) THEN
    CALL ABOR1_SFX('ABORT: ARO_PUT_SIC.F90 - DIFFERENT SIZES')
  ELSE
    IF (GSEA) THEN
      IF(YSURFEX_ARO_CUR%SM%S%LHANDLE_SIC) THEN
        CALL PACK_SAME_RANK(YSURFEX_ARO_CUR%U%NR_SEA,PFIELD(NINDX1:NINDX2),YSURFEX_ARO_CUR%SM%S%XFSIC)

        WHERE(YSURFEX_ARO_CUR%SM%S%XFSIC < 0.001) YSURFEX_ARO_CUR%SM%S%XFSIC = 0.0
        WHERE(YSURFEX_ARO_CUR%SM%S%XFSIC > 1.0  ) YSURFEX_ARO_CUR%SM%S%XFSIC = 1.0
      ENDIF
    ENDIF
  ENDIF
ENDDO

END SUBROUTINE ARO_PUT_SIC

