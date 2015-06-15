!     #######################################################
      SUBROUTINE ARO_PUT_SST(KI,PFIELD)
!     #######################################################
!
!    PURPOSE
!    -------
!    Take the SST field from atmospheric model and
!    fills the XSST buffer in SURFEX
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
USE MODD_SURF_ATM_N,     ONLY : NSIZE_SEA, NR_SEA
!
USE MODD_SEAFLUX_N,      ONLY : XSST
!
USE MODI_PACK_SAME_RANK
USE MODI_ABOR1_SFX
USE MODI_GOTO_SURFEX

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

  CALL GOTO_SURFEX(NBLOCK,.TRUE.)

  ! FLAG for SEA points
  GSEA = NSIZE_SEA  >0

  IF ( SIZE(NR_SEA) /= NSIZE_SEA ) THEN
    CALL ABOR1_SFX('ABORT: ARO_PUT_SST.F90 - DIFFERENT SIZES')
  ELSE
    IF (GSEA) THEN
      CALL PACK_SAME_RANK(NR_SEA,PFIELD(NINDX1:NINDX2),XSST)
    ENDIF
  ENDIF
ENDDO

END SUBROUTINE ARO_PUT_SST
