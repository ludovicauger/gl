      SUBROUTINE EJGVCORIAD(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                     KSPSTA,KSPEND)

!**** *EJGVCORIAD*    - TRANSFORMATION OF MODEL FIELDS - ADJOINT

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL ETA LEVELS TO EIGENVECTOR SPACE AND MULTIPLY
!        BY SQUARE ROOT OF THE EIGENVALUES - INVERSE ADJOINT

!**   INTERFACE.
!     ----------

!        *CALL* *EJGVCORIAD(...)*

!        PSPVORG Vorticity columns                      (input/output)
!        PSPDIVG Divergence columns                     (input/output)
!        PSPTG   Temperature columns                    (input/output)
!        PSPQG   Humidity columns                       (input/output)
!        PSPSPG  Surface pressure                       (input/output)
!        KSPSTA  First Spectral column                  (input)
!        KSPEND  Last Spectral column                   (input)

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *MATMUL* = Fortran 90 intrinsic

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA  *CNRM/GMAP/EXT*    (based on JGVCORIAD)

!     MODIFICATIONS.
!     --------------
!     Original: 97-05-20
!     Modified  97-11-13 A. Horanyi : phasing with ARPEGE

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
      USE YOMJG    , ONLY : LVTPEC   ,LNOQ     ,LSTABAL  ,FGEDVNS  ,
     &            FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,
     &            FGEDVNQ  ,FGEGVNQ
      USE YOMLAP   , ONLY : NVALUE
      USE YEMLAP   , ONLY : MVALUE
      USE YOMMP    , ONLY : MYSETV   ,NPTRSV

      IMPLICIT LOGICAL(L)


      INTEGER,INTENT(IN) :: KSPSTA,KSPEND
      REAL,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
      REAL,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPSPG(:)
! === END OF INTERFACE BLOCK ===
      REAL ZSPG(NFLEVG,KSPSTA:KSPEND)
      REAL ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1,KSPSTA:KSPEND)

#include "fkstar.h"

!     ------------------------------------------------------------------

!*    1.    LOOP OVER ALL SPECTRAL COLUMNS
!           ------------------------------

      IF (LVTPEC) THEN

        IOFF=NPTRSV(MYSETV)-1

!     ------------------------------------------------------------------

!*    2.  PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!         ERROR CORRELATION MATRICES
!         AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!         --------------------------------------------------


!*    2.1 VORTICITY

        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          IM=MVALUE(JNM+IOFF)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          CALL MXVA(FGEDVNS(1,1,IKSTAR),NFLEVG,1,PSPVORG(1,JNM),1
     &             ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO
        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            PSPVORG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNS(JLEV,IKSTAR)
          ENDDO
        ENDDO

!*    2.2 DIVERGENCE

        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          IM=MVALUE(JNM+IOFF)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          CALL MXVA(FGEDVND(1,1,IKSTAR),NFLEVG,1,PSPDIVG(1,JNM),1
     &             ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO
        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            PSPDIVG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVND(JLEV,IKSTAR)
          ENDDO
        ENDDO

!*    2.3 UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

        IF(.NOT.LSTABAL)THEN
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            CALL MXVA(FGEDVNU(1,1,IKSTAR),NFLEVG,1,PSPTG(1,JNM),1
     &               ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              IM=MVALUE(JNM+IOFF)
              IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
              PSPTG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNU(JLEV,IKSTAR)
            ENDDO
          ENDDO
        ELSE
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            ZSPG3(1:NFLEVG,JNM)=PSPTG(1:NFLEVG,JNM)
            ZSPG3(NFLEVG+1,JNM)=PSPSPG(JNM)
            CALL MXVA(FGEDVNU(1,1,IKSTAR),NFLEVG+1,1,ZSPG3(1,JNM),1
     &               ,ZSPG2(1,JNM),1,NFLEVG+1,NFLEVG+1)
            PSPSPG(JNM)=ZSPG2(NFLEVG+1,JNM)/FGEGVNU(NFLEVG+1,IKSTAR)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              IM=MVALUE(JNM+IOFF)
              IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
              PSPTG(JLEV,JNM)=ZSPG2(JLEV,JNM)/FGEGVNU(JLEV,IKSTAR)
            ENDDO
          ENDDO
        ENDIF

!*    2.4 HUMIDITY

        IF (.NOT.LNOQ) THEN
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            CALL MXVA(FGEDVNQ(1,1,IKSTAR),NFLEVG,1,PSPQG(1,JNM),1
     &               ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              IM=MVALUE(JNM+IOFF)
              IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
              PSPQG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNQ(JLEV,IKSTAR)
            ENDDO
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EJGVCORIAD
