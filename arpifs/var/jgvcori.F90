SUBROUTINE JGVCORI(PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,KSPSTA,KSPEND)

!**** *JGVCORI*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!               -   INVERSE

!**   INTERFACE.
!     ----------

!        *CALL* *JGVCORI(...)*

!        PSPVORG Vorticity columns                      (input/output)
!        PSPDIVG Divergence columns                     (input/output)
!        PSPTG   Temperature columns                    (input/output)
!        PSPGFL  GFL columns                            (input/output)
!        PSPO3G  Ozone columns                          (input/output)
!        PSPSPG  Surface pressure                       (input/output)
!        KSPSTA  First Spectral column                  (input)
!        KSPEND  Last Spectral column                   (input)

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *MATMUL* = Fortran 90 intrinsic
!             *MXVA*   = Matrix times Vector

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        E. ANDERSSON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Original: 94-03-03 CVART1I based on CVARU1I by BILL HECKLEY
!     Modified  94-09-20 F. Bouttier : rename to JGVCORI (to do only vert
!                                  correls) and multitask on M (not N)
!     Modified  95-06-06 L.Isaksen  Reordering of spectral arrays
!     Modified  95-12-15 M.Hamrud   Removed ref. to LNONSEP
!     Modified  96-05-05 L.Isaksen  Adapted for Message Passing
!     Modified  96-07-25 E.Andersson Fujitsu vectorisation
!     Modified  96-08-27 J. Derber  Implement Ps correlations
!     Modified  97-09-05 E. Holm    Included ozone

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMJG    , ONLY : FGEDVNS  ,&
            &FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,&
            &FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3
USE YOMLAP   , ONLY : NVALUE
USE YOMMP    , ONLY : MYSETV   ,NPTRSV
USE YOM_YGFL , ONLY : YQ,YO3


IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND
REAL_B,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG(:,:),PSPGFLG(:,:,:),PSPSPG(:)
! === END OF INTERFACE BLOCK ===
REAL_B :: ZSPG(NFLEVG,KSPSTA:KSPEND)
REAL_B :: ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1,KSPSTA:KSPEND)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, IOFF, JLEV, JNM,I,J


!     ------------------------------------------------------------------

!*    1.    LOOP OVER ALL SPECTRAL COLUMNS
!           ------------------------------


IOFF=NPTRSV(MYSETV)-1

!     ------------------------------------------------------------------

!*    2.  DIVIDE BY THE SQUARE ROOT OF THE EIGENVALUES AND
!*        TRANSFORM FROM EIGENVECTOR SPACE TO MODEL ETA LEVELS
!         ----------------------------------------------------

!*    2.1 VORTICITY

CALL GSTATS(1097,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,I,J,JLEV)
DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM+IOFF)
  DO I=1,NFLEVG
    ZSPG(I,JNM)=_ZERO_
    DO J=1,NFLEVG
       ZSPG(I,JNM)=ZSPG(I,JNM)+FGEDVNS(J,I,IN)*PSPVORG(J,JNM)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNS(JLEV,IN)
    PSPVORG(JLEV,JNM)=_ZERO_
  ENDDO
  DO J=1,NFLEVG
    DO I=1,NFLEVG
       PSPVORG(I,JNM)=PSPVORG(I,JNM)+FGEDVNS(I,J,IN)*ZSPG(J,JNM)
    ENDDO
  ENDDO
 
!*    2.2 DIVERGENCE

  IN=NVALUE(JNM+IOFF)
  DO I=1,NFLEVG
    ZSPG(I,JNM)=_ZERO_
    DO J=1,NFLEVG
       ZSPG(I,JNM)=ZSPG(I,JNM)+FGEDVND(J,I,IN)*PSPDIVG(J,JNM)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVND(JLEV,IN)
    PSPDIVG(JLEV,JNM)=_ZERO_
  ENDDO
  DO J=1,NFLEVG
    DO I=1,NFLEVG
       PSPDIVG(I,JNM)=PSPDIVG(I,JNM)+FGEDVND(I,J,IN)*ZSPG(J,JNM)
    ENDDO
  ENDDO

!*    2.3 UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

  IN=NVALUE(JNM+IOFF)
  DO JLEV=1,NFLEVG
    ZSPG2(JLEV,JNM)=PSPTG(JLEV,JNM)
  ENDDO
  ZSPG2(NFLEVG+1,JNM)=PSPSPG(JNM)
  DO I=1,NFLEVG+1
    ZSPG3(I,JNM)=_ZERO_
    DO J=1,NFLEVG+1
      ZSPG3(I,JNM)=ZSPG3(I,JNM)+FGEDVNU(J,I,IN)*ZSPG2(J,JNM)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG+1
     ZSPG3(JLEV,JNM)=ZSPG3(JLEV,JNM)/FGEGVNU(JLEV,IN)
     ZSPG2(JLEV,JNM)=_ZERO_
  ENDDO
  DO J=1,NFLEVG+1
    DO I=1,NFLEVG+1
       ZSPG2(I,JNM)=ZSPG2(I,JNM)+FGEDVNU(I,J,IN)*ZSPG3(J,JNM)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    PSPTG(JLEV,JNM)=ZSPG2(JLEV,JNM)
  ENDDO
  PSPSPG(JNM)=ZSPG2(NFLEVG+1,JNM)
ENDDO
!$OMP END PARALLEL DO


!*    2.4 HUMIDITY

IF (YQ%LSP) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,I,J,JLEV)
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    DO I=1,NFLEVG
      ZSPG(I,JNM)=_ZERO_
      DO J=1,NFLEVG
        ZSPG(I,JNM)=ZSPG(I,JNM)+FGEDVNQ(J,I,IN)*PSPGFLG(J,JNM,YQ%MPSP)
      ENDDO
    ENDDO
    DO JLEV=1,NFLEVG
      ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNQ(JLEV,IN)
      PSPGFLG(JLEV,JNM,YQ%MPSP)=_ZERO_
    ENDDO
    DO J=1,NFLEVG
      DO I=1,NFLEVG
        PSPGFLG(I,JNM,YQ%MPSP)=PSPGFLG(I,JNM,YQ%MPSP)+&
         &FGEDVNQ(I,J,IN)*ZSPG(J,JNM)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!*    2.5 OZONE

IF (YO3%LSP) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,I,J,JLEV)
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    DO I=1,NFLEVG
      ZSPG(I,JNM)=_ZERO_
      DO J=1,NFLEVG
        ZSPG(I,JNM)=ZSPG(I,JNM)+FGEDVNO3(J,I,IN)*PSPGFLG(J,JNM,YO3%MPSP)
      ENDDO
    ENDDO
    DO JLEV=1,NFLEVG
      ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNO3(JLEV,IN)
      PSPGFLG(JLEV,JNM,YO3%MPSP)=_ZERO_
    ENDDO
    DO J=1,NFLEVG
      DO I=1,NFLEVG
        PSPGFLG(I,JNM,YO3%MPSP)=PSPGFLG(I,JNM,YO3%MPSP)+&
         & FGEDVNO3(I,J,IN)*ZSPG(J,JNM)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF
CALL GSTATS(1097,1)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGVCORI
