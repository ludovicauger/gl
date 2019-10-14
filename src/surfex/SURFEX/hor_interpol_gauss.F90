!SFX_LIC Copyright 1994-2014 CNRS, Meteo-France and Universite Paul Sabatier
!SFX_LIC This is part of the SURFEX software governed by the CeCILL-C licence
!SFX_LIC version 1. See LICENSE, CeCILL-C_V1-en.txt and CeCILL-C_V1-fr.txt  
!SFX_LIC for details. version 1.
!     #########
SUBROUTINE HOR_INTERPOL_GAUSS(KLUOUT,PFIELDIN,PFIELDOUT)
!     #################################################################################
!
!!****  *HOR_INTERPOL_GAUSS* - Interpolation from a gaussian grid
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      M. Jidane   Dec 2013 : initialize NNI if not already done
!!------------------------------------------------------------------
!
USE MODD_SURFEX_MPI, ONLY : NRANK, NPIO
USE MODD_HORIBL, ONLY : LGLOBLON, LGLOBS, LGLOBN, XILO1H, XILO2H, NINLOH, &
                        XLA, XOLA, XOLO, NP, XLOPH
USE MODD_PREP,       ONLY : XLAT_OUT, XLON_OUT, LINTERP
USE MODD_GRID_GAUSS, ONLY : XILA1, XILO1, XILA2, XILO2, NINLA, NINLO, NILEN, LROTPOLE, &
<<<<<<< HEAD
                              XLAP, XLOP, XCOEF, XLAT, XLON
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_HORIBL_SURF_GRIDIN
USE MODI_HORIBL_SURF_VALUE
USE MODI_HORIBL_SURF_EXTRAP
=======
                              XLAP, XLOP, XCOEF, XILATARRAY
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_ADAPT_HORIBL_SURF
USE MODI_HORIBL_SURF
!
>>>>>>> mf-CY46T1_bf.02
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL, DIMENSION(:,:), INTENT(IN)    :: PFIELDIN  ! field to interpolate horizontally
REAL, DIMENSION(:,:), INTENT(OUT)   :: PFIELDOUT ! interpolated field
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:,:), POINTER :: ZFIELDIN0=>NULL()
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZFIELDIN 
!
INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: ILSMIN  
INTEGER, DIMENSION(:,:), ALLOCATABLE :: IMASKIN  ! input mask
INTEGER, DIMENSION(:), ALLOCATABLE :: IMASKOUT ! output mask
INTEGER, DIMENSION(:), POINTER :: IMASK=>NULL()
INTEGER, DIMENSION(SIZE(NP,1),SIZE(NP,2)) :: IP
INTEGER                         :: INO, INL     ! output number of points
INTEGER                         :: JL, JI    ! loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
!
!*      1.    Allocations
!
IF (LHOOK) CALL DR_HOOK('HOR_INTERPOL_GAUSS',0,ZHOOK_HANDLE)
INO = SIZE(XLAT_OUT)
INL = SIZE(PFIELDOUT,2)
!
ALLOCATE(IMASKOUT(INO))
IMASKOUT = 1
!
IF (NNI==0) NNI=NILEN
ALLOCATE(IMASKIN (NNI,INL))
!
IF (NRANK==NPIO) THEN
  IMASKIN(:,:) = 1.
  WHERE(PFIELDIN(:,:)==XUNDEF) IMASKIN(:,:) = 0.
ENDIF

ALLOCATE(ZFIELDIN(INO,INL,12))
ALLOCATE(ILSMIN(INO,INL,12))
!
CALL HORIBL_SURF_GRIDIN(NINLA,NINLO,NNI,PFIELDIN(:,:),INO, &
                        .FALSE.,KLUOUT,LGLOBS,LGLOBN,LGLOBLON,NP, &
                        ZFIELDIN0,ZFIELDIN,ILSMIN,IMASKIN,IMASKOUT,IMASK)
!
DO JL=1,SIZE(NP,2)
  DO JI = 1,SIZE(NP,1)
    IP(JI,JL) = IMASK(NP(JI,JL))
  ENDDO
ENDDO
!
<<<<<<< HEAD
DO JL=1,SIZE(PFIELDOUT,2)
  !
  CALL HORIBL_SURF_VALUE(NNI,INO,PFIELDOUT(:,JL),LINTERP,ZFIELDIN(:,JL,:),ILSMIN(:,JL,:),&
                         XOLO,XOLA,XLA,XLOPH,IMASKIN(:,JL),IMASKOUT)
  !
ENDDO
=======
IF (ALLOCATED(XILATARRAY)) THEN
   CALL ADAPT_HORIBL_SURF(XILATARRAY,XILA1,XILO1,XILA2,XILO2,NINLA,NINLO,NNI, &
                            PFIELDIN(:,JL),INO,ZLON,ZLAT,PFIELDOUT(:,JL),.FALSE.,  &
                            KLUOUT,LINTERP,.TRUE.,IMASKIN,IMASKOUT)
ELSE
  CALL HORIBL_SURF(XILA1,XILO1,XILA2,XILO2,NINLA,NINLO,NNI,PFIELDIN(:,JL),INO,ZLON,ZLAT,PFIELDOUT(:,JL), &
                .FALSE.,KLUOUT,LINTERP,IMASKIN,IMASKOUT)  
ENDIF
END DO
>>>>>>> mf-CY46T1_bf.02
!
 CALL HORIBL_SURF_EXTRAP(XILA1,XILO1H,XILA2,XILO2H,NINLA,NINLO,NNI,PFIELDIN,&
                         INO,IP,XLON,XLAT,PFIELDOUT,KLUOUT,LINTERP)
!
!*      5.    Deallocations
!
IMASK => NULL()
DEALLOCATE(IMASKIN )
DEALLOCATE(IMASKOUT)
DEALLOCATE(ZFIELDIN0)
DEALLOCATE(ZFIELDIN)
DEALLOCATE(ILSMIN)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOR_INTERPOL_GAUSS',1,ZHOOK_HANDLE)
<<<<<<< HEAD
=======
 CONTAINS
!
!     ##########################################################################
SUBROUTINE ARPEGE_STRETCH_A(KN,PLAP,PLOP,PCOEF,PLAR,PLOR,PLAC,PLOC)
!     ##########################################################################
!!****  *ARPEGE_STRETCH_A* - Projection to Arpege stretched grid
!!
!!   PURPOSE
!!   -------
!!
!!   Projection from standard Lat,Lon grid to Arpege stretched grid
!!
!!   METHOD
!!   ------
!!
!!   The projection is defined in two steps :
!!    1. A rotation to place the stretching pole at the north pole
!!    2. The stretching
!!   This routine is a basic implementation of the informations founded in 
!!     'Note de travail Arpege n#3'
!!     'Transformation de coordonnees'
!!     J.F.Geleyn 1988
!!   This document describes a slightly different transformation in 3 steps. Only the
!!   two first steps are to be taken in account (at the time of writing this paper has
!!   not been updated).
!!
!!   EXTERNAL
!!   --------
!!
!!
!!   IMPLICIT ARGUMENTS
!!   ------------------
!!
!!   REFERENCE
!!   ---------
!!
!!   This routine is based on : 
!!     'Note de travail ARPEGE' number 3
!!     by J.F. GELEYN (may 1988)
!!
!!   AUTHOR
!!   ------
!!
!!   V.Bousquet
!!
!!   MODIFICATIONS
!!   -------------
!!
!!   Original       07/01/1999
!!   V. Masson      01/2004    Externalization of surface
!!
!
! 0. DECLARATIONS
! ---------------
!
  USE MODD_CSTS,ONLY : XPI
>>>>>>> mf-CY46T1_bf.02
!
END SUBROUTINE HOR_INTERPOL_GAUSS
