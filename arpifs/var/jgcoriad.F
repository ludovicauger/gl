      SUBROUTINE JGCORIAD(LDTOUQ,KSPSTA,KSPEND)

!**** *JGCORIAD*    - INTERFACE TO MULTIPLICATION/DIVISION
!*                    BY SQRT OF INVERSE CORRELATION MATRIX

!     PURPOSE.
!     --------

!        MULTIPLICATION/DIVISION OF NORMALISED
!        BACKGROUND ERRORS IN SPECTRAL SPACE BY
!        SQRT OF INVERSE CORRELATION MATRIX

!**   INTERFACE.
!     ----------

!        *CALL* *JGCORIAD*

!        INPUT:
!                LDTOUQ : .TRUE. The Q field may be modified
!                         .FALSE. The Q field is not touched
!                KSPSTA : First spectral coefficients handled
!                KSPEND : Last spectral columns handled

!     METHOD.
!     -------
!        For each zonal wave number M, divide by square root of
!              1) horizontal correlations
!              2) vertical correlations

!     EXTERNALS.
!     ----------
!        JGHCORIAD, JGVCORIAD, JGHCOSIAD

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        F. Bouttier   *CNRM/GMAP*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL     94-10-07
!        L. Isaksen   95-06-06 Reordering of spectral arrays
!        Mats Hamrud  95-12-15 Remove NFGM .ne. 1, cleaning
!        L. Isaksen   96-05-05 Adapted for Message Passing
!        E.Holm       97-08-20 Ozone included
!        S. Issara    97-05-20 ALADIN 3DVAR
!        M. Siroka    98-05-04 phasing new Jb + ALADIN
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,
     &            NSPEC2   ,NUMP     ,LSPO3
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPO3     ,SPSP
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
      USE YOMJG    , ONLY : LNOQ     ,NGEOCOR
      USE YOMCT0   , ONLY : NPRTRV   ,LELAM
      USE YOMMUL   , ONLY : M
      USE YOMMP    , ONLY : NSPEC2V

      IMPLICIT LOGICAL (L)

      LOGICAL LDTOUQ

      INTERFACE
#include "jghcori.h"
#include "jgvcoriad.h"
#include "ejghcori.h"
#include "ejgvcoriad.h"
#include "trmtos.h"
#include "trstom.h"
      END INTERFACE

      REAL ZSPVORG(NFLEVG,NSPEC2V), ZSPDIVG(NFLEVG,NSPEC2V)
      REAL ZSPTG(NFLEVG,NSPEC2V),   ZSPQG(NFLEVG,NSPEC2V)
      REAL ZSPO3G(NFLEVG,NSPEC2V),  ZSPSP(NSPEC2V)

!     ------------------------------------------------------------------

!*    1.    HOMOGENEOUS ISOTROPIC CORRELATIONS ON WORK SPHERE
!           -------------------------------------------------

      IF(NGEOCOR.EQ.1)THEN

!       1.4  Multiply by horizontal horizontal correlations
!            JGHCORI is self-adjoint

        IF (LELAM) THEN
          CALL EJGHCORI(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPSP,KSPSTA,KSPEND,
     &                 NVALUE)
        ELSE
          CALL JGHCORI(LDTOUQ,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,
     &               KSPSTA,KSPEND,NVALUE)
        ENDIF

        IF (NPRTRV.GT.1) THEN

!         1.1  Transpose spectral data to vertical columns

          IBUFLEN=MAX((5*NFLSUR+1)*NSPEC2,(5*NFLEVG+1)*NSPEC2V)

          CALL TRMTOS(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,
     &                ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,
     &                IBUFLEN,1,.FALSE.)

!         1.2  Multiply by vertical correlations

          IF (LELAM) THEN
            CALL EJGVCORIAD(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSP,
     &                     1,NSPEC2V)
          ELSE      
            CALL JGVCORIAD(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,
     &                     1,NSPEC2V)
          ENDIF

!         1.3  Transpose spectral data back to level structure

          CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSP,
     &                SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,
     &                IBUFLEN,1,.FALSE.,.FALSE.)
        ELSE
          IF (LELAM) THEN
            CALL EJGVCORIAD(SPVOR,SPDIV,SPT,SPQ,SPSP,
     &                   KSPSTA,KSPEND)
          ELSE           
            CALL JGVCORIAD(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,
     &                   KSPSTA,KSPEND)
          ENDIF
        ENDIF

!*    2.    HOMOGENEOUS ISOTROPIC CORRELS ON DESTRETCHED SPHERE
!           ---------------------------------------------------

      ELSEIF(NGEOCOR.EQ.2)THEN

!       2.1 Work array dimensioning and overdimensioning

        IDIM=3*NFLEVL
        IF(LDTOUQ .AND. .NOT.LNOQ) IDIM=IDIM+NFLEVL
        IF(LSPO3) IDIM=IDIM+NFLEVL
        ISURDIM=1-MOD(IDIM,2)
        IDIM=IDIM+ISURDIM

!        2.2  Multitasking loop on M

        DO
          ICOUNT=INCINT(M,1)
          IF(ICOUNT.GT.NUMP) EXIT
          IM=MYMS(ICOUNT)
          ISP2STA=NASM0(IM)
          ISP2END=NASM0(IM)+2*(NSMAX+1-IM)-1

!         2.4  Horizontal correls on destretched sphere

          CALL JGHCOSIAD(LDTOUQ,IDIM,IM,ISP2STA,ISP2END)

!         2.3  Vertical correls on work sphere (not for nonsep case)

          CALL JGVCORIAD(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,
     &                   ISP2STA,ISP2END)

        ENDDO

      ELSE
        CALL ABOR1('UNAUTHORIZED NGEOCOR IN JGCOR')
      ENDIF

      RETURN
      END SUBROUTINE JGCORIAD
