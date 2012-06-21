SUBROUTINE JGVCORI(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,KSPSTA,KSPEND)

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
!        PSPQG   Humidity columns                       (input/output)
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

USE YOMDIM   , ONLY : NFLEVG   ,LSPO3
USE YOMJG    , ONLY : LNOQ     ,FGEDVNS  ,&
            &FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,&
            &FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3
USE YOMLAP   , ONLY : NVALUE
USE YOMMP    , ONLY : MYSETV   ,NPTRSV


IMPLICIT NONE



INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND
REAL_B,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPO3G(:,:),PSPSPG(:)
! === END OF INTERFACE BLOCK ===
REAL_B :: ZSPG(NFLEVG,KSPSTA:KSPEND)
REAL_B :: ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, IOFF, JLEV, JNM


!     ------------------------------------------------------------------

!*    1.    LOOP OVER ALL SPECTRAL COLUMNS
!           ------------------------------


IOFF=NPTRSV(MYSETV)-1

!     ------------------------------------------------------------------

!*    2.  DIVIDE BY THE SQUARE ROOT OF THE EIGENVALUES AND
!*        TRANSFORM FROM EIGENVECTOR SPACE TO MODEL ETA LEVELS
!         ----------------------------------------------------

!*    2.1 VORTICITY

DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM+IOFF)
  CALL MXVA(FGEDVNS(1,1,IN),NFLEVG,1,PSPVORG(1,JNM),1 &
   &,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
ENDDO
DO JLEV=1,NFLEVG
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNS(JLEV,IN)
  ENDDO
ENDDO
DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM+IOFF)
  CALL MXVA(FGEDVNS(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1 &
   &,PSPVORG(1,JNM),1,NFLEVG,NFLEVG)
ENDDO

!*    2.2 DIVERGENCE

DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM+IOFF)
  CALL MXVA(FGEDVND(1,1,IN),NFLEVG,1,PSPDIVG(1,JNM),1 &
   &,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
ENDDO
DO JLEV=1,NFLEVG
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVND(JLEV,IN)
  ENDDO
ENDDO
DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM+IOFF)
  CALL MXVA(FGEDVND(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1 &
   &,PSPDIVG(1,JNM),1,NFLEVG,NFLEVG)
ENDDO

!*    2.3 UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

DO JLEV=1,NFLEVG
  ZSPG2(JLEV,KSPSTA:KSPEND)=PSPTG(JLEV,KSPSTA:KSPEND)
ENDDO
ZSPG2(NFLEVG+1,KSPSTA:KSPEND)=PSPSPG(KSPSTA:KSPEND)
DO JNM=KSPSTA,KSPEND
  IN=NVALUE(JNM+IOFF)
  CALL MXVA(FGEDVNU(1,1,IN),NFLEVG+1,1,ZSPG2(1,JNM),1 &
   &,ZSPG3,1,NFLEVG+1,NFLEVG+1)
  ZSPG3(:)=ZSPG3(:)/FGEGVNU(:,IN)
  CALL MXVA(FGEDVNU(1,1,IN),1,NFLEVG+1,ZSPG3,1 &
   &,ZSPG2(1,JNM),1,NFLEVG+1,NFLEVG+1)
ENDDO
DO JLEV=1,NFLEVG
  PSPTG(JLEV,KSPSTA:KSPEND)=ZSPG2(JLEV,KSPSTA:KSPEND)
ENDDO
PSPSPG(KSPSTA:KSPEND)=ZSPG2(NFLEVG+1,KSPSTA:KSPEND)

!*    2.4 HUMIDITY

IF (.NOT.LNOQ) THEN
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    CALL MXVA(FGEDVNQ(1,1,IN),NFLEVG,1,PSPQG(1,JNM),1 &
     &,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
  ENDDO
  DO JLEV=1,NFLEVG
    DO JNM=KSPSTA,KSPEND
      IN=NVALUE(JNM+IOFF)
      ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNQ(JLEV,IN)
    ENDDO
  ENDDO
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    CALL MXVA(FGEDVNQ(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1 &
     &,PSPQG(1,JNM),1,NFLEVG,NFLEVG)
  ENDDO
ENDIF

!*    2.5 OZONE

IF (LSPO3) THEN
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    CALL MXVA(FGEDVNO3(1,1,IN),NFLEVG,1,PSPO3G(1,JNM),1 &
     &,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
  ENDDO
  DO JLEV=1,NFLEVG
    DO JNM=KSPSTA,KSPEND
      IN=NVALUE(JNM+IOFF)
      ZSPG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNO3(JLEV,IN)
    ENDDO
  ENDDO
  DO JNM=KSPSTA,KSPEND
    IN=NVALUE(JNM+IOFF)
    CALL MXVA(FGEDVNO3(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1 &
     &,PSPO3G(1,JNM),1,NFLEVG,NFLEVG)
  ENDDO
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGVCORI
