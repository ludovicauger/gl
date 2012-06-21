SUBROUTINE JGHCOSIAD(LDTOUQ,KDIM,KM,KSPSTA,KSPEND)

!**** *JGHCOSIAD*    - INTERFACE TO MULTIPLICATION BY HORIZONTAL INVERSE
!                   MATRIX OF CORRELATIONS ON DESTRETCHED SPHERE (INV ADJ)

!     PURPOSE.
!     --------

!        Multitasked division by correlations of stretched model

!**   INTERFACE.
!     ----------

!        *CALL* *JGHCOSIAD(LDTOUQ,KM)*

!        INPUT:
!                LDTOUQ : .TRUE. The Q field may be modified
!                         .FALSE. The Q field is not touched
!                  KDIM : Work array dimension
!                    KM : Zonal wavenumber to process
!                KSPSTA : First spectral coefficients handled
!                KSPEND : Last spectral columns handled

!     METHOD.
!     -------
!        1) Convert spectral coeffs to destretched sphere
!        2) Multiply by homogeneous inverse correlations
!        3) Return coeffs to work sphere

!     EXTERNALS.
!     ----------
!        SPDICOAD

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        F. Bouttier   *CNRM/GMAP*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL      95-02-13
!        L.Isaksen     95-06-06   Reordering of spectral arrays
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1, cleaning
!        F.Veerse      95-10-12   NFLEV/NFLSUR correction
!        L.Isaksen     96-05-05   Adapted for Message passing
!        E.Holm        97-09-08   Included ozone
!        M.Hamrud      03-08-01   GFL introduction
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSPEC2   ,NCMAX    ,&
            &NCPEC2   ,NTMAX    ,NTPEC2
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPO3
USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULCONT
USE YOMLAP   , ONLY : NACM0    ,NATM0    ,NCVALUE  ,NSTREL
USE YOM_YGFL , ONLY : YGFL     ,YQ       ,YO3

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KSPEND
INTEGER_M :: KSPSTA




LOGICAL LDTOUQ
INTEGER_M :: KM
REAL_B :: ZTBUF(KDIM,NTPEC2), ZCBUF(KDIM,NCPEC2)
REAL_B :: ZCVOR(NFLSUR,NCPEC2), ZCDIV(NFLSUR,NCPEC2)
REAL_B :: ZCT(NFLSUR,NCPEC2), ZCGFL(NFLSUR,NCPEC2,YGFL%NUMSPFLDS)
REAL_B :: ZCSP(NCPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADD, ICMXSUR, ITMXSUR, JL, JS


INTERFACE
#include "jghcori.h"
END INTERFACE

!     ------------------------------------------------------------------

!*    1.    TRANSFER COEFFICIENTS TO WORK ARRAYS
!           ------------------------------------

!       Set top of triangle to zero 
ZTBUF(:,:)=_ZERO_

!       Concatenate all fields for vectorization

DO JL=1,NFLEVL
  DO JS=1,NSPEC2
    ZTBUF(JL,NSTREL(JS))=SPVOR(JL,JS)
    ZTBUF(NFLEVL+JL,NSTREL(JS))=SPDIV(JL,JS)
    ZTBUF(NFLEVL*2+JL,NSTREL(JS))=SPT(JL,JS)
  ENDDO
ENDDO
IADD=NFLEVL*3
IF (LDTOUQ .AND. YQ%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NSPEC2
      ZTBUF(IADD+JL,NSTREL(JS))=SPQ(JL,JS)
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF (YO3%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NSPEC2
      ZTBUF(IADD+JL,NSTREL(JS))=SPO3(JL,JS)
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF(IADD > KDIM) CALL ABOR1('ERROR, JGHCOSIAD 100: KDIM')

!*    2.    GO TO DESTRETCHED SPHERE
!           ------------------------

ITMXSUR=NTMAX+1+MOD(NTMAX,2)
ICMXSUR=NCMAX+1+MOD(NCMAX,2)
CALL SPDICOAD(NULCONT,NULOUT,IADD,KDIM,&
            &NTMAX,ITMXSUR,NATM0,NTPEC2,&
            &NCMAX,ICMXSUR,NACM0,NCPEC2,&
            &KM,-1,ZTBUF,ZCBUF)

!*    3.    MULTIPLY BY CORRELATIONS
!           ------------------------

!        3.1. Deconcatenate in truncation ncmax

DO JL=1,NFLEVL
  DO JS=1,NCPEC2
    ZCVOR(JL,JS)=ZCBUF(JL,JS)
    ZCDIV(JL,JS)=ZCBUF(NFLEVL+JL,JS)
    ZCT(JL,JS)=ZCBUF(NFLEVL*2+JL,JS)
  ENDDO
ENDDO
IADD=NFLEVL*3
IF (LDTOUQ .AND. YQ%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NCPEC2
      ZCGFL(JL,JS,YQ%MPSP)=ZCBUF(IADD+JL,JS)
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF (YO3%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NCPEC2
      ZCGFL(JL,JS,YO3%MPSP)=ZCBUF(IADD+JL,JS)
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF(IADD > KDIM) CALL ABOR1('ERROR, JGHCOSIAD 310: KDIM')

!       3.2 Multiply

!          Remember JGHCORI is selfadjoint
CALL JGHCORI(LDTOUQ,ZCVOR,ZCDIV,ZCT,ZCGFL,ZCSP,KSPSTA,KSPEND,NCVALUE)

!       3.3 Reconcatenate

DO JL=1,NFLEVL
  DO JS=1,NCPEC2
    ZCBUF(JL,JS)=ZCVOR(JL,JS)
    ZCBUF(NFLEVL+JL,JS)=ZCDIV(JL,JS)
    ZCBUF(NFLEVL*2+JL,JS)=ZCT(JL,JS)
  ENDDO
ENDDO
IADD=NFLEVL*3
IF (LDTOUQ .AND. YQ%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NCPEC2
      ZCBUF(IADD+JL,JS)=ZCGFL(JL,JS,YQ%MPSP)
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF (YO3%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NCPEC2
      ZCBUF(IADD+JL,JS)=ZCGFL(JL,JS,YO3%MPSP)
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF(IADD > KDIM) CALL ABOR1('ERROR, JGHCOSIAD 330: KDIM')

!*    4.    BACK TO WORK SPHERE
!           -------------------

CALL SPDICOAD(NULDILA,NULOUT,IADD,KDIM,&
            &NTMAX,ITMXSUR,NATM0,NTPEC2,&
            &NCMAX,ICMXSUR,NACM0,NCPEC2,&
            &KM,1,ZTBUF,ZCBUF)

!*    5.    BACK FROM WORK ARRAYS
!           ---------------------

DO JL=1,NFLEVL
  DO JS=1,NSPEC2
    SPVOR(JL,JS)=ZTBUF(JL,NSTREL(JS))
    SPDIV(JL,JS)=ZTBUF(NFLEVL+JL,NSTREL(JS))
    SPT(JL,JS)=ZTBUF(NFLEVL*2+JL,NSTREL(JS))
  ENDDO
ENDDO
IADD=NFLEVL*3
IF (LDTOUQ .AND. YQ%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NSPEC2
      SPQ(JL,JS)=ZTBUF(IADD+JL,NSTREL(JS))
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF (YO3%LSP) THEN
  DO JL=1,NFLEVL
    DO JS=1,NSPEC2
      SPO3(JL,JS)=ZTBUF(IADD+JL,NSTREL(JS))
    ENDDO
  ENDDO
  IADD=IADD+NFLEVL
ENDIF
IF(IADD > KDIM) CALL ABOR1('ERROR, JGHCOSIAD 500: KDIM')


RETURN
END SUBROUTINE JGHCOSIAD
