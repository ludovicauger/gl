      SUBROUTINE JGHCOS(LDTOUQ,KDIM,KM,KSPSTA,KSPEND)

!**** *JGHCOS*    - INTERFACE TO MULTIPLICATION BY HORIZONTAL INVERSE
!                   MATRIX OF CORRELATIONS ON DESTRETCHED SPHERE

!     PURPOSE.
!     --------

!        Multitasked division by correlations of stretched model

!**   INTERFACE.
!     ----------

!        *CALL* *JGHCOS(LDTOUQ,KDIM,KM,KSPSTA,KSPEND)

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
!        SPDICO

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
!        E. Holm       97-08-20   Included ozone
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSPEC2   ,NCMAX    ,
     &            NCPEC2   ,NTMAX    ,NTPEC2   ,LSPO3
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPO3
      USE YOMCT0   , ONLY : LMESSP   
      USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULCONT
      USE YOMJG    , ONLY : LNOQ
      USE YOMLAP   , ONLY : NACM0    ,NATM0    ,NCVALUE  ,NSTREL

      IMPLICIT LOGICAL (L)


      LOGICAL LDTOUQ
      REAL ZTBUF(KDIM,NTPEC2), ZCBUF(KDIM,NCPEC2)
      REAL ZCVOR(NFLSUR,NCPEC2), ZCDIV(NFLSUR,NCPEC2)
      REAL ZCT(NFLSUR,NCPEC2), ZCQ(NFLSUR,NCPEC2)
      REAL ZCO3(NFLSUR,NCPEC2), ZCSP(NCPEC2)
      INTERFACE
#include "jghcor.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*    1.    TRANSFER COEFFICIENTS TO WORK ARRAYS
!           ------------------------------------
!       Set to zero between nspec2 and ntpec2

      ZTBUF(:,:)=0.
!       Concatenate all fields for vectorization
      DO JL=1,NFLEVL
        DO JS=1,NSPEC2
          ZTBUF(JL,NSTREL(JS))=SPVOR(JL,JS)
          ZTBUF(NFLEVL+JL,NSTREL(JS))=SPDIV(JL,JS)
          ZTBUF(NFLEVL*2+JL,NSTREL(JS))=SPT(JL,JS)
        ENDDO
      ENDDO
      IADD=NFLEVL*3
      IF (LDTOUQ .AND. .NOT.LNOQ) THEN
        DO JL=1,NFLEVL
          DO JS=1,NSPEC2
            ZTBUF(IADD+JL,NSTREL(JS))=SPQ(JL,JS)
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF (LSPO3) THEN
        DO JL=1,NFLEVL
          DO JS=1,NSPEC2
            ZTBUF(IADD+JL,NSTREL(JS))=SPO3(JL,JS)
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF(IADD.GT.KDIM) CALL ABOR1('JGHCOS: ERROR1, KDIM TOO SMALL')

!*    2.    GO TO DESTRETCHED SPHERE
!           ------------------------

      ITMXSUR=NTMAX+1+MOD(NTMAX,2)
      ICMXSUR=NCMAX+1+MOD(NCMAX,2)
      CALL SPDICO(NULDILA,NULOUT,LMESSP,IADD,KDIM,
     &            NTMAX,ITMXSUR,NATM0,NTPEC2,
     &            NCMAX,ICMXSUR,NACM0,NCPEC2,
     &            KM,1,ZTBUF,ZCBUF)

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
      IF (LDTOUQ .AND. .NOT.LNOQ) THEN
        DO JL=1,NFLEVL
          DO JS=1,NCPEC2
            ZCQ(JL,JS)=ZCBUF(IADD+JL,JS)
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF (LSPO3) THEN
        DO JL=1,NFLEVL
          DO JS=1,NSPEC2
            ZCO3(JL,JS)=ZCBUF(IADD+JL,JS)
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF(IADD.GT.KDIM) CALL ABOR1('JGHCOS: ERROR2, KDIM TOO SMALL')

!       3.2 Multiply

      CALL JGHCOR(LDTOUQ,ZCVOR,ZCDIV,ZCT,ZCQ,ZCO3,ZCSP,
     &            KSPSTA,KSPEND,NCVALUE)

!       3.3 Reconcatenate

      DO JL=1,NFLEVL
        DO JS=1,NCPEC2
          ZCBUF(JL,JS)=ZCVOR(JL,JS)
          ZCBUF(NFLEVL+JL,JS)=ZCDIV(JL,JS)
          ZCBUF(NFLEVL*2+JL,JS)=ZCT(JL,JS)
        ENDDO
      ENDDO
      IADD=NFLEVL*3
      IF (LDTOUQ .AND. .NOT.LNOQ) THEN
        DO JL=1,NFLEVL
          DO JS=1,NCPEC2
            ZCBUF(IADD+JL,JS)=ZCQ(JL,JS)
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF (LSPO3) THEN
        DO JL=1,NFLEVL
          DO JS=1,NSPEC2
            ZCBUF(IADD+JL,JS)=ZCO3(JL,JS)
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF(IADD.GT.KDIM) CALL ABOR1('JGHCOS: ERROR3, KDIM TOO SMALL')

!*    4.    BACK TO WORK SPHERE
!           -------------------

      CALL SPDICO(NULCONT,NULOUT,LMESSP,IADD,KDIM,
     &            NTMAX,ITMXSUR,NATM0,NTPEC2,
     &            NCMAX,ICMXSUR,NACM0,NCPEC2,
     &            KM,-1,ZTBUF,ZCBUF)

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
      IF (LDTOUQ .AND. .NOT.LNOQ) THEN
        DO JL=1,NFLEVL
          DO JS=1,NSPEC2
            SPQ(JL,JS)=ZTBUF(IADD+JL,NSTREL(JS))
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF (LSPO3) THEN
        DO JL=1,NFLEVL
          DO JS=1,NSPEC2
            SPO3(JL,JS)=ZTBUF(IADD+JL,NSTREL(JS))
          ENDDO
        ENDDO
        IADD=IADD+NFLEVL
      ENDIF
      IF(IADD.GT.KDIM) CALL ABOR1('JGHCOS: ERROR4, KDIM TOO SMALL')

      RETURN
      END SUBROUTINE JGHCOS
