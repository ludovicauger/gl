      SUBROUTINE EJGVCORI(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                   KSPSTA,KSPEND)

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
!        PSPQG   Humidity columns                       (input/output)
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
      REAL ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1)

#include "fkstar.h"

!     ------------------------------------------------------------------

!*    1.    LOOP OVER ALL SPECTRAL COLUMNS
!           ------------------------------

      IF (LVTPEC) THEN

        IOFF=NPTRSV(MYSETV)-1

!     ------------------------------------------------------------------

!*    2.  DIVIDE BY THE SQUARE ROOT OF THE EIGENVALUES AND
!*        TRANSFORM FROM EIGENVECTOR SPACE TO MODEL ETA LEVELS
!         ----------------------------------------------------

!*    2.1 VORTICITY

        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            ZSPG(JLEV,JNM)=PSPVORG(JLEV,JNM)/FGEGVNS(JLEV,IKSTAR)
          ENDDO
        ENDDO
        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          IM=MVALUE(JNM+IOFF)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          CALL MXVA(FGEDVNS(1,1,IKSTAR),1,NFLEVG,ZSPG(1,JNM),1
     &             ,PSPVORG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO

!*    2.2 DIVERGENCE

        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            ZSPG(JLEV,JNM)=PSPDIVG(JLEV,JNM)/FGEGVND(JLEV,IKSTAR)
          ENDDO
        ENDDO
        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          IM=MVALUE(JNM+IOFF)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          CALL MXVA(FGEDVND(1,1,IKSTAR),1,NFLEVG,ZSPG(1,JNM),1
     &             ,PSPDIVG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO

!*    2.3 UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

        IF(.NOT.LSTABAL)THEN
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              IM=MVALUE(JNM+IOFF)
              IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
              ZSPG(JLEV,JNM)=PSPTG(JLEV,JNM)/FGEGVNU(JLEV,IKSTAR)
            ENDDO
          ENDDO
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            CALL MXVA(FGEDVNU(1,1,IKSTAR),1,NFLEVG,ZSPG(1,JNM),1
     &               ,PSPTG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              IM=MVALUE(JNM+IOFF)
              IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
              ZSPG2(JLEV,JNM)=PSPTG(JLEV,JNM)/FGEGVNU(JLEV,IKSTAR)
            ENDDO
          ENDDO
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            ZSPG2(NFLEVG+1,JNM)=PSPSPG(JNM)/FGEGVNU(NFLEVG+1,IKSTAR)
            CALL MXVA(FGEDVNU(1,1,IKSTAR),1,NFLEVG+1,ZSPG2(1,JNM),1
     &               ,ZSPG3,1,NFLEVG+1,NFLEVG+1)
            PSPTG(1:NFLEVG,JNM)=ZSPG3(1:NFLEVG)
            PSPSPG(JNM)=ZSPG3(NFLEVG+1)
          ENDDO
        ENDIF

!*    2.4 HUMIDITY

        IF (.NOT.LNOQ) THEN
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              IM=MVALUE(JNM+IOFF)
              IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
              ZSPG(JLEV,JNM)=PSPQG(JLEV,JNM)/FGEGVNQ(JLEV,IKSTAR)
            ENDDO
          ENDDO
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            CALL MXVA(FGEDVNQ(1,1,IKSTAR),1,NFLEVG,ZSPG(1,JNM),1
     &               ,PSPQG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EJGVCORI
