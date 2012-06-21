      SUBROUTINE EJGVCOR(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                  KSPSTA,KSPEND)

!**** *JGVCOR*    - TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES

!**   INTERFACE.
!     ----------

!        *CALL* *EJGVCOR(...)*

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

!        S. ISSARA  *CNRM/GMAP/EXT* (based on JGVCOR)

!     MODIFICATIONS.
!     --------------
!     Original: 97-05-09
!     Modified: 97-11-12 A. Horanyi phasing with ARPEGE

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
      USE YOMJG    , ONLY : LVTPEC   ,LNOQ     ,LSTABAL  ,FGEDVNS  ,
     &            FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,
     &            FGEDVNQ  ,FGEGVNQ
      USE YOMMP    , ONLY : MYSETB   ,NPTRSV
      USE YOMLAP   , ONLY : NVALUE
      USE YEMLAP   , ONLY : MVALUE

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

        IOFF=NPTRSV(MYSETB)-1

!     ------------------------------------------------------------------

!*    2.  PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!         ERROR CORRELATION MATRICES
!         AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!         --------------------------------------------------------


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
            PSPVORG(JLEV,JNM)=ZSPG(JLEV,JNM)*FGEGVNS(JLEV,IKSTAR)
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
            PSPDIVG(JLEV,JNM)=ZSPG(JLEV,JNM)*FGEGVND(JLEV,IKSTAR)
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
              PSPTG(JLEV,JNM)=ZSPG(JLEV,JNM)*FGEGVNU(JLEV,IKSTAR)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            ZSPG2(JLEV,KSPSTA:KSPEND)=PSPTG(JLEV,KSPSTA:KSPEND)
          ENDDO
          ZSPG2(NFLEVG+1,KSPSTA:KSPEND)=PSPSPG(KSPSTA:KSPEND)
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            IM=MVALUE(JNM+IOFF)
            IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
            CALL MXVA(FGEDVNU(1,1,IKSTAR),NFLEVG+1,1,ZSPG2(1,JNM),1
     &               ,ZSPG3,1,NFLEVG+1,NFLEVG+1)
            PSPTG(1:NFLEVG,JNM)=ZSPG3(1:NFLEVG)*FGEGVNU(1:NFLEVG,IKSTAR)
            PSPSPG(JNM)=ZSPG3(NFLEVG+1)*FGEGVNU(NFLEVG+1,IKSTAR)
          ENDDO
        ENDIF

!*    2.4 HUMIDITY

        IF(.NOT.LNOQ) THEN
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
              PSPQG(JLEV,JNM)=ZSPG(JLEV,JNM)*FGEGVNQ(JLEV,IKSTAR)
            ENDDO
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EJGVCOR
