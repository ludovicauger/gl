SUBROUTINE EJGVCORI(PSPVORG,PSPDIVG,PSPTG,PSPGFLG,PSPSPG,KSPSTA,KSPEND)

!**** *EJGVCORI*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!               -   INVERSE

!**   INTERFACE.
!     ----------

!        *CALL* *EJGVCORI(...)*

!        PSPVORG Vorticity columns                      (input/output)
!        PSPDIVG Divergence columns                     (input/output)
!        PSPTG   Temperature columns                    (input/output)
!        PSPGFL  GFL columns                            (input/output)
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

!        S. ISSARA  *CNRM/GMAP/EXT*

!     MODIFICATIONS.
!     --------------
!     Original: 97-05-20
!     Modified  97-11-13 A. Horanyi: phasing with ARPEGE
!     C. Fischer 99-11-04 Phase with CY21T2_r5 (remove lstabal,lvtpec)
!                         and make it self-adjoint (direct+transpose mxva)
!     C. Fischer 03-04-08 Restructured for cy26 ... in a scalar way (IBM)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
USE YOMJG    , ONLY : FGEDVNS  ,&
            &FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,&
            &FGEDVNQ  ,FGEGVNQ
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMMP    , ONLY : MYSETV   ,NPTRSV
USE YOM_YGFL , ONLY : YQ


IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND
REAL_B,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG(:,:),PSPGFLG(:,:,:),PSPSPG(:)
! === END OF INTERFACE BLOCK ===
REAL_B :: ZSPG(NFLEVG,KSPSTA:KSPEND)
REAL_B :: ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1,KSPSTA:KSPEND)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IKSTAR, IM, IN, IOFF, JLEV, JNM,I,J


#include "fkstar.h"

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
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,IM,IKSTAR,I,J,JLEV)
DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM+IOFF)
  IM=MVALUE(JNM+IOFF)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
  DO I=1,NFLEVG
    ZSPG(I,JNM)=_ZERO_
    DO J=1,NFLEVG
       ZSPG(I,JNM)=ZSPG(I,JNM)+FGEDVNS(J,I,IKSTAR)*PSPVORG(J,JNM)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNS(JLEV,IKSTAR)
    PSPVORG(JLEV,JNM)=_ZERO_
  ENDDO
  DO J=1,NFLEVG
    DO I=1,NFLEVG
       PSPVORG(I,JNM)=PSPVORG(I,JNM)+FGEDVNS(I,J,IKSTAR)*ZSPG(J,JNM)
    ENDDO
  ENDDO

!*    2.2 DIVERGENCE

  IN=NVALUE(JNM+IOFF)
  IM=MVALUE(JNM+IOFF)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
  DO I=1,NFLEVG
    ZSPG(I,JNM)=_ZERO_
    DO J=1,NFLEVG
       ZSPG(I,JNM)=ZSPG(I,JNM)+FGEDVND(J,I,IKSTAR)*PSPDIVG(J,JNM)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVND(JLEV,IKSTAR)
    PSPDIVG(JLEV,JNM)=_ZERO_
  ENDDO
  DO J=1,NFLEVG
    DO I=1,NFLEVG
       PSPDIVG(I,JNM)=PSPDIVG(I,JNM)+FGEDVND(I,J,IKSTAR)*ZSPG(J,JNM)
    ENDDO
  ENDDO

!*    2.3 UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

  IN=NVALUE(JNM+IOFF)
  IM=MVALUE(JNM+IOFF)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
  DO JLEV=1,NFLEVG
    ZSPG2(JLEV,JNM)=PSPTG(JLEV,JNM)
  ENDDO
  ZSPG2(NFLEVG+1,JNM)=PSPSPG(JNM)
  DO I=1,NFLEVG+1
    ZSPG3(I,JNM)=_ZERO_
    DO J=1,NFLEVG+1
      ZSPG3(I,JNM)=ZSPG3(I,JNM)+FGEDVNU(J,I,IKSTAR)*ZSPG2(J,JNM)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG+1
     ZSPG3(JLEV,JNM)=ZSPG3(JLEV,JNM)/FGEGVNU(JLEV,IKSTAR)
     ZSPG2(JLEV,JNM)=_ZERO_
  ENDDO
  DO J=1,NFLEVG+1
    DO I=1,NFLEVG+1
       ZSPG2(I,JNM)=ZSPG2(I,JNM)+FGEDVNU(I,J,IKSTAR)*ZSPG3(J,JNM)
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
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,IM,IKSTAR,I,J,JLEV)
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    IM=MVALUE(JNM+IOFF)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO I=1,NFLEVG
      ZSPG(I,JNM)=_ZERO_
      DO J=1,NFLEVG
        ZSPG(I,JNM)=ZSPG(I,JNM)+FGEDVNQ(J,I,IKSTAR)*PSPGFLG(J,JNM,YQ%MPSP)
      ENDDO
    ENDDO
    DO JLEV=1,NFLEVG
      ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNQ(JLEV,IKSTAR)
      PSPGFLG(JLEV,JNM,YQ%MPSP)=_ZERO_
    ENDDO
    DO J=1,NFLEVG
      DO I=1,NFLEVG
        PSPGFLG(I,JNM,YQ%MPSP)=PSPGFLG(I,JNM,YQ%MPSP)+&
         &FGEDVNQ(I,J,IKSTAR)*ZSPG(J,JNM)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF
CALL GSTATS(1097,1)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EJGVCORI
