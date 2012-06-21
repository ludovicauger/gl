SUBROUTINE SUALSPA


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LNHDYN   ,NPRINTLEV,LALLOPR,LFULLIMP
USE YOMDIM   , ONLY : NFTHER   ,NFPASS   ,NFLSUR   ,NSPEC2   ,&
            &NS3D     ,LSPT     ,LSPQ     ,LSPO3    ,LSPL     ,&
            &LSPI     ,NFLEVG
USE YOMSP    , ONLY : SPA3     ,SPVOR    ,SPDIV    ,SPHV     ,&
            &SPT      ,SPQ      ,SPO3     ,SPW      ,SPS      ,&
            &SPSPD    ,SPSVD    ,SPSV
USE YOMLUN   , ONLY : NULOUT
USE YOMFIMP  , ONLY : SPA3DIAG,&
            &SPVORX, SPTX, SPDIVO, SPDIVINC, SPDIVTD, SPDIVRH ,&
            &SPDIVX
USE YOMAUX   , ONLY : LVDAUX   ,NSVDAUX  ,SPA3AUX  ,SPVDAUX

#ifdef DOC

!**** *SUALSPA * - Routine to allocate space for SPA3

!     Purpose.
!     --------
!           Allocate space for SPA3

!**   Interface.
!     ----------
!        *CALL* *SUALSPA*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-26
!        Ryad El Khatib- 94/11/10 Non-hydrostatic variables
!        L.Isaksen  95-06-06 Reordering of spectral arrays
!        L.Isaksen  96-02-20 Adapted for Message Passing
!     R. El Khatib  98-04-23 make the pointers point somewhere in any case for safety
!        E.Holm     97-11-18 Ozone included
!     R. El Khatib  01-08-20 make Ozone pointer point somewhere in any case for safety
!        P.Smolikova 02-09-30 SPA3AUX allocation for d4 in NH
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IPT, JF,JN,JV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLP


LLP = NPRINTLEV >= 1.OR. LALLOPR
IF (.NOT.ALLOCATED(SPA3)) ALLOCATE(SPA3(NFLSUR,NSPEC2,NS3D))
!$OMP PARALLEL DO PRIVATE(JF,JN,JV)
DO JN=1,NSPEC2
  DO JV=1,NS3D
    DO JF=1,NFLSUR
      SPA3(JF,JN,JV)=_ZERO_
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO
IF(LLP) THEN
  WRITE(NULOUT,9990) 'SPA3     ',SIZE(SPA3     ),SHAPE(SPA3     )
ENDIF
SPVOR => SPA3(1:NFLSUR,1:NSPEC2,1)
SPDIV => SPA3(1:NFLSUR,1:NSPEC2,2)
IF(NFTHER > 0) THEN
  SPHV => SPA3(1:NFLSUR,1:NSPEC2,3:2+NFTHER)
ELSE
  SPHV => SPA3(1:1,1:1,1:1)
ENDIF
IPT = 3
IF(LSPT) THEN
  SPT => SPA3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ELSE
  SPT => SPA3(1:1,1:1,1)
ENDIF
IF(LSPQ) THEN
  SPQ => SPA3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ELSE
  SPQ => SPA3(1:1,1:1,1)
ENDIF
IF(LSPO3) THEN
  SPO3 => SPA3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ELSE
  SPO3 => SPA3(1:1,1:1,1)
ENDIF
IF(LSPL) THEN
  SPW => SPA3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ELSE
  SPW => SPA3(1:1,1:1,1)
ENDIF
IF(LSPI) THEN
  SPS => SPA3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ELSE
  SPS => SPA3(1:1,1:1,1)
ENDIF
IF(LNHDYN) THEN
  SPSPD => SPA3(1:NFLSUR,1:NSPEC2,IPT)
  IPT=IPT+1
  SPSVD => SPA3(1:NFLSUR,1:NSPEC2,IPT)
  IPT=IPT+1
ELSE
  SPSPD => SPA3(1:1,1:1,1)
  SPSVD => SPA3(1:1,1:1,1)
ENDIF
IF(NFPASS > 0) THEN
  SPSV => SPA3(1:NFLSUR,1:NSPEC2,2+NFTHER+1:2+NFTHER+NFPASS)
ELSE
  SPSV => SPA3(1:1,1:1,1:1)
ENDIF

IF (LVDAUX) THEN
  ALLOCATE(SPA3AUX(NFLSUR,NSPEC2,NSVDAUX))
!$OMP PARALLEL DO PRIVATE(JF,JN,JV)
  DO JN=1,NSPEC2
    DO JV=1,NSVDAUX
      DO JF=1,NFLSUR
        SPA3AUX(JF,JN,JV)=_ZERO_
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  IF(LLP) THEN
    WRITE(NULOUT,9990) 'SPA3AUX  ',SIZE(SPA3AUX  ),SHAPE(SPA3AUX  )
  ENDIF
  SPVDAUX => SPA3AUX(1:NFLSUR,1:NSPEC2,1)
ELSE
  ! * useless SPA3AUX and SPVDAUX, arrays dimensioned with 1 for caution.
  ALLOCATE(SPA3AUX(1,1,1))
  SPVDAUX => SPA3AUX(1:1,1:1,1)
ENDIF

IF(LFULLIMP)THEN

  IF (.NOT.ALLOCATED(SPA3DIAG))THEN
    ALLOCATE(SPA3DIAG(NFLSUR,NSPEC2,3))

    ALLOCATE(SPDIVO(NFLEVG,NSPEC2))
    ALLOCATE(SPDIVINC(NFLEVG,NSPEC2))
    ALLOCATE(SPDIVTD(NFLEVG,NSPEC2))
    ALLOCATE(SPDIVRH(NFLEVG,NSPEC2))

!$OMP PARALLEL DO PRIVATE(JF,JN,JV)
    DO JV=1,7
      DO JN=1,NSPEC2
        DO JF=1,NFLSUR
         SPA3DIAG(JF,JN,JV)=_ZERO_
        ENDDO
      ENDDO
    ENDDO
!$OMP END PARALLEL DO

  IF(LLP) THEN
    WRITE(NULOUT,9990) 'SPA3DIAG ',SIZE(SPA3DIAG ),SHAPE(SPA3DIAG )
  ENDIF
!    ------ Extra diagnostic pointers
  SPVORX   => SPA3DIAG(1:NFLSUR,1:NSPEC2,1)
  SPTX     => SPA3DIAG(1:NFLSUR,1:NSPEC2,2)
  SPDIVX   => SPA3DIAG(1:NFLSUR,1:NSPEC2,3)

  ENDIF

ENDIF
!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)


RETURN
END SUBROUTINE SUALSPA


