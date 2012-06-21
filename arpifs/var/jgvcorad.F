      SUBROUTINE JGVCORAD(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,
     &                    KSPSTA,KSPEND)

!**** *JGVCORAD*  - TRANSFORMATION OF MODEL FIELDS - ADJOINT

!     PURPOSE.
!     --------

!           PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!           ERROR CORRELATION MATRICES
!           AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!             - ADJOINT

!**   INTERFACE.
!     ----------

!        *CALL* *JGVCORAD(...)*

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
!             *MXVA*   = Matrix times vector 

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        E. ANDERSSON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Original: 94-03-03 CVART1AD based on CVARU1AD by BILL HECKLEY
!     Modified  94-10-10 F. Bouttier : rename to JGVCORAD (to do only
!                           vert correls) & multitask on M (not N)
!     Modified  95-06-06 L.Isaksen   Reordering of spectral arrays
!     Modified  95-12-15 M.Hamrud removed refs to LNONSEP
!     Modified  96-05-05 L.Isaksen Adapted for Message Passing
!     Modified  96-07-25 E.Andersson Fujitsu vectorisation
!     Modified  96-12-16 F.Bouttier implement J.Derber's option
!     Modified  97-08-20 E.Holm    Ozone included

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,LSPO3
      USE YOMJG    , ONLY : LVTPEC   ,LNOQ     ,LSTABAL  ,FGEDVNS  ,
     &            FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,
     &            FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3
      USE YOMLAP   , ONLY : NVALUE
      USE YOMMP    , ONLY : MYSETV   ,NPTRSV

      IMPLICIT LOGICAL(L)


      INTEGER,INTENT(IN) :: KSPSTA,KSPEND
      REAL,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
      REAL,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPO3G(:,:),PSPSPG(:)
! === END OF INTERFACE BLOCK ===
      REAL ZSPG(NFLEVG,KSPSTA:KSPEND)
      REAL ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1)

!     ------------------------------------------------------------------

!*    1.    LOOP OVER ALL SPECTRAL COLUMNS
!           ------------------------------

      IF (LVTPEC) THEN

        IOFF=NPTRSV(MYSETV)-1

!     ------------------------------------------------------------------

!*    2.  PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!         ERROR CORRELATION MATRICES
!         AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!         --------------------------------------------------------

!*    2.1 VORTICITY

        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            ZSPG(JLEV,JNM)=PSPVORG(JLEV,JNM)*FGEGVNS(JLEV,IN)
          ENDDO
        ENDDO
        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          CALL MXVA(FGEDVNS(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1
     &             ,PSPVORG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO

!*    2.2 DIVERGENCE

        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            ZSPG(JLEV,JNM)=PSPDIVG(JLEV,JNM)*FGEGVND(JLEV,IN)
          ENDDO
        ENDDO
        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          CALL MXVA(FGEDVND(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1
     &             ,PSPDIVG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO

!*    2.3 UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

        IF(.NOT.LSTABAL)THEN
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              ZSPG(JLEV,JNM)=PSPTG(JLEV,JNM)*FGEGVNU(JLEV,IN)
            ENDDO
          ENDDO
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            CALL MXVA(FGEDVNU(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1
     &               ,PSPTG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
        ELSE
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            ZSPG3(1:NFLEVG)=PSPTG(1:NFLEVG,JNM)*FGEGVNU(1:NFLEVG,IN)
            ZSPG3(NFLEVG+1)=PSPSPG(JNM)*FGEGVNU(NFLEVG+1,IN)
            CALL MXVA(FGEDVNU(1,1,IN),1,NFLEVG+1,ZSPG3,1
     &               ,ZSPG2(1,JNM),1,NFLEVG+1,NFLEVG+1)
          ENDDO
          DO JLEV=1,NFLEVG
            PSPTG(JLEV,KSPSTA:KSPEND)=ZSPG2(JLEV,KSPSTA:KSPEND)
          ENDDO
          PSPSPG(KSPSTA:KSPEND)=ZSPG2(NFLEVG+1,KSPSTA:KSPEND)
        ENDIF

!*    2.4 HUMIDITY

        IF (.NOT.LNOQ) THEN
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              ZSPG(JLEV,JNM)=PSPQG(JLEV,JNM)*FGEGVNQ(JLEV,IN)
            ENDDO
          ENDDO
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            CALL MXVA(FGEDVNQ(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1
     &               ,PSPQG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
        ENDIF
 
!*    2.5 OZONE
 
        IF (LSPO3) THEN
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              ZSPG(JLEV,JNM)=PSPO3G(JLEV,JNM)*FGEGVNO3(JLEV,IN)
            ENDDO
          ENDDO
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            CALL MXVA(FGEDVNO3(1,1,IN),1,NFLEVG,ZSPG(1,JNM),1
     &               ,PSPO3G(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE JGVCORAD
