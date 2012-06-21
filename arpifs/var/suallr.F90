SUBROUTINE SUALLR

!**** *SUALLR * - Allocate additional space for first guess.

!     Purpose.
!     --------
!           Allocate space for the grid-point and spectral first guess.
!           Compute the absolute address for each field for future use
!           in POINTER statements.

!**   Interface.
!     ----------
!        *CALL* *SUALLR*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------
!        Common  YOMDIM
!      ( Pointer block  YOMGT7 ,to be added)
!        Pointer block  YOMSP

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        ALLOCA - from Memory Manager

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-05-19
!        MODIFIED BY D. VASILJEVIC : 90-11-15
!        Modified by L.Labbe : 93-04-15 - reference array including orography -
!        Roberto Buizza : 93-10-28 To apply the covariance matrix constraint
!                                  when computing the optimal perturbations
!                                  in conf=601 
!        L. Isaksen : 95-06-06 - Reordering of spectral arrays
!        E. Holm    : 97-12-01 - Ozone included 
!        C. Fischer : 99-12-06 - allocate sp7velt1 pointer
!        M.Hamrud   : 03-08-01 - GFL introduction
!        C. Fischer : 03-09-30 - introduce Aladin mean wind
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY :   LRUBC    ,LELAM
USE YOMDIM   , ONLY : NFTHER   , &
 & NFLSUR   ,NSPEC2   ,LSPT     ,NFLEVL  
USE YOMLUN   , ONLY : NULOUT
USE YOMSP    , ONLY : SP7A3    ,SP7A2    ,SP7VOR   ,&
 & SP7DIV   ,SP7HV    ,SP7T     ,SP7Q     ,SP7O3    ,&
 & SP7W     ,SP7S     ,SP7D2D   ,SP7SP    ,&
 & SP7VELT1 ,SP7GFL   ,SP7A1    ,SP7UB    ,SP7VB  
USE YOMCVA   , ONLY : NVA3D   ,NVA2D    ,NVA1D
USE YOM_YGFL , ONLY : YGFL, YQ, YL, YI, YO3

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IOFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

!*       1.1   ALL FIELDS.
IF (LHOOK) CALL DR_HOOK('SUALLR',0,ZHOOK_HANDLE)
ALLOCATE(SP7A3(NFLSUR,NSPEC2,NVA3D))
WRITE(NULOUT,9990) 'SP7A3    ',SIZE(SP7A3    ),SHAPE(SP7A3    )
ALLOCATE(SP7A2(NSPEC2,NVA2D))
WRITE(NULOUT,9990) 'SP7A2    ',SIZE(SP7A2    ),SHAPE(SP7A2    )
SP7VOR => SP7A3(1:NFLSUR,1:NSPEC2,1)
SP7DIV => SP7A3(1:NFLSUR,1:NSPEC2,2)
IF(NFTHER > 0) THEN
  SP7HV => SP7A3(1:NFLSUR,1:NSPEC2,3:2+NFTHER)
  IF(LSPT) THEN
    SP7T => SP7A3(1:NFLSUR,1:NSPEC2,3)
  ENDIF
ENDIF
IOFF=2+NFTHER
IF(YGFL%NUMSPFLDSJB > 0) THEN
  SP7GFL => SP7A3(1:NFLSUR,1:NSPEC2,IOFF+1:IOFF+YGFL%NUMSPFLDSJB)
ELSE
  SP7GFL => SP7A3(1:1,1:1,1:1)
ENDIF
IF(YQ%LSPJB) THEN
  SP7Q => SP7A3(1:NFLSUR,1:NSPEC2,IOFF+YQ%MPSPJB)
ELSE
  SP7Q => SP7A3(1:1,1:1,1)
ENDIF
IF(YO3%LSPJB) THEN
  SP7O3 => SP7A3(1:NFLSUR,1:NSPEC2,IOFF+YO3%MPSPJB)
ELSE
  SP7O3 => SP7A3(1:1,1:1,1)
ENDIF
IF(YL%LSPJB) THEN
  SP7W => SP7A3(1:NFLSUR,1:NSPEC2,IOFF+YL%MPSPJB)
ELSE
  SP7W => SP7A3(1:1,1:1,1)
ENDIF
IF(YI%LSPJB) THEN
  SP7S => SP7A3(1:NFLSUR,1:NSPEC2,IOFF+YI%MPSPJB)
ELSE
  SP7S => SP7A3(1:1,1:1,1)
ENDIF

IF(NVA2D > 0) THEN
  SP7D2D => SP7A2(1:NSPEC2,1:NVA2D)
  SP7SP  => SP7A2(1:NSPEC2,1)
  IF (LRUBC) THEN
    SP7VELT1 => SP7A2(1:NSPEC2,2)
  ELSE
    SP7VELT1 => SP7A2(1:NSPEC2,1)
  ENDIF
ENDIF

IF(LELAM) THEN
  ALLOCATE(SP7A1(NFLEVL,2))
ELSE
  ALLOCATE(SP7A1(1,2))
ENDIF
WRITE(NULOUT,9990) 'SP7A1    ',SIZE(SP7A1    ),SHAPE(SP7A1    )
IF(LELAM) THEN
  SP7UB => SP7A1(1:NFLEVL,1)
  SP7VB => SP7A1(1:NFLEVL,2)
ELSE
  IF(ASSOCIATED(SP7UB)) NULLIFY(SP7UB)
  IF(ASSOCIATED(SP7VB)) NULLIFY(SP7VB)
ENDIF

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',9I8)

IF (LHOOK) CALL DR_HOOK('SUALLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUALLR
