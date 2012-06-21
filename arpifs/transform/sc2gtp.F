      SUBROUTINE SC2GTP(KGL1,KGL2,KFIELDS,POLE0,POLE1,POLE2,
     &                  PGA,PVOR,PDIV,PU,PV,PHV,PSV,PSP,
     &                  PUL,PVL,PHVL,PSVL,PSPL,PHVM,PSVM,PSPM,LDDERR)

!**** *SC2GTP* - Copy Fourier values at poles into proper place

!     Purpose.  Zeros the pole rows. Copies the values computed in
!     --------  LTPOLE into the proper place for wave-numbers 0,1 and 2.

!**   Interface.
!     ----------
!       *CALL* *SC2GTP(...)*

!        Explicit arguments :
!        --------------------  KGL1 - first latitude
!                              KGL2 - last latitude
!                              KFIELDS - number of fields in PGA
!                              POLE0 - wavenumber 0 pole values (input)
!                              POLE1 - wavenumber 1 pole values (input)
!                              POLE2 - wavenumber 2 pole values (input)
!                              PGA - grid point array           (output)
!                              PVOR - vorticity                 (output)
!                              PU   - divergence                (output)
!                              PV   - u wind                    (output)
!                              PHV  - v wind                    (output)
!                              PSV  - ther.var.                 (output)
!                              PSP  - pass.scal.var.            (output)
!                              PUL  - surf. pres. var.          (output)
!                              PVL  - u wind/dlambda            (output)
!                              PHVL - v wind/dlambda            (output)
!                              PSVL - ther. var./dlambda        (output)
!                              PSPL - pass. scal. var./dlambda  (output)
!                              PSPL - surf. pres. var./dlambda  (output)
!                              PHVM - ther. var./dmu            (output)
!                              PSVM - pass. scal. var./dmu      (output)
!                              PSPM - surf. pres. var./dmu      (output)
!                              LDDERR - .TRUE. if derivatives req.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-01
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFTHER   ,NFPASS   ,
     &            NPROMAG  ,LVOR     ,LGRAQ    ,LADER    ,LUVDER
      USE YOMGEM   , ONLY : NMEN
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMMP    , ONLY : NPSP

      IMPLICIT LOGICAL (L)


      REAL POLE0(2*NFLEVL*(4+NFTHER+NFPASS)+2*NPSP,2)
      REAL POLE1(4*NFLEVL*(1+NFTHER+NFPASS)+4*NPSP,2)
      REAL POLE2(4*NFLEVL                    ,2)
      REAL PGA (NPROMAG,KFIELDS)
      REAL PVOR(NPROMAG,NFLEVL)
      REAL PDIV(NPROMAG,NFLEVL)
      REAL PU  (NPROMAG,NFLEVL)
      REAL PV  (NPROMAG,NFLEVL)
      REAL PSV (NPROMAG,NFLEVL,NFPASS)
      REAL PHV (NPROMAG,NFLEVL,NFTHER)
      REAL PSP (NPROMAG)
      REAL PUL (NPROMAG,NFLEVL)
      REAL PVL (NPROMAG,NFLEVL)
      REAL PSVL(NPROMAG,NFLEVL,NFPASS)
      REAL PHVL(NPROMAG,NFLEVL,NFTHER)
      REAL PSPL(NPROMAG)
      REAL PSVM(NPROMAG,NFLEVL,NFPASS)
      REAL PHVM(NPROMAG,NFLEVL,NFTHER)
      REAL PSPM(NPROMAG)

!     ------------------------------------------------------------------

!*       1.    ZERO POLE ROWS.
!              ---------------
      DO JGL=KGL1,KGL2
        IF(JGL.EQ.0) THEN
          LLPOLR=.TRUE.
          IPOLE=1
        ELSEIF(JGL.EQ.NDGL+1) THEN
          LLPOLR=.TRUE.
          IPOLE=2
        ELSE
          LLPOLR=.FALSE.
        ENDIF

        IF(LLPOLR) THEN
          IST=NSTABUF(JGL)+1
          IEND=NSTABUF(JGL)+2*(NMEN(JGL)+1)
          DO JFLD=1,KFIELDS
            DO JROF=IST,IEND
              PGA(JROF,JFLD)=0.0
            ENDDO
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!*       2.    FILL POLE ROWS IN APPROPRIATE PLACES.
!              -------------------------------------

        IF(LLPOLR) THEN
          IM=0
          IR=IST+2*IM
          II=IR+1

!*       2.1      VORTICITY
          IF(LVOR.AND.LADER.AND.LDDERR) THEN
            IVOR=1
            DO JLEV=1,NFLEVL
              PVOR(IR,JLEV)=POLE0(IVOR+2*(JLEV-1)  ,IPOLE)
              PVOR(II,JLEV)=POLE0(IVOR+2*(JLEV-1)+1,IPOLE)
            ENDDO
          ENDIF

!*       2.2      DIVERGENCE
          IF(LADER.AND.LDDERR) THEN
            IDIV=2*NFLEVL+1
            DO JLEV=1,NFLEVL
              PDIV(IR,JLEV)=POLE0(IDIV+2*(JLEV-1)  ,IPOLE)
              PDIV(II,JLEV)=POLE0(IDIV+2*(JLEV-1)+1,IPOLE)
            ENDDO
          ENDIF

!*       2.3      THERMODYNAMIC VARIABLES

          DO JV=1,NFTHER
            IA=4*NFLEVL*2+2*NPSP+NFPASS*2*NFLEVL+(JV-1)*2*NFLEVL+1
            DO JLEV=1,NFLEVL
              PHV(IR,JLEV,JV)=POLE0(IA  +2*(JLEV-1)  ,IPOLE)
              PHV(II,JLEV,JV)=POLE0(IA  +2*(JLEV-1)+1,IPOLE)
            ENDDO
          ENDDO

!*       2.4      PASSIVE SCALARS.

          DO JV=1,NFPASS
            IA=4*NFLEVL*2+2*NPSP+(JV-1)*2*NFLEVL+1
            DO JLEV=1,NFLEVL
              PSV(IR,JLEV,JV)=POLE0(IA  +2*(JLEV-1)  ,IPOLE)
              PSV(II,JLEV,JV)=POLE0(IA  +2*(JLEV-1)+1,IPOLE)
            ENDDO
          ENDDO

!*       2.5      SURFACE PRESSURE

          IF(NPSP.EQ.1) THEN
            IA=8*NFLEVL+1
            PSP(IR)=POLE0(IA               ,IPOLE)
            PSP(II)=POLE0(IA             +1,IPOLE)
          ENDIF

!     ------------------------------------------------------------------

!*       3.    VECTOR FIELDS
!              -------------

!*       3.1      U AND V
          IM=1
          IR=IST+2*IM
          II=IR+1
          IU=1
          IV=2*NFLEVL+1
          DO JLEV=1,NFLEVL
            PU(IR,JLEV)=POLE1(IU+2*(JLEV-1)  ,IPOLE)
            PU(II,JLEV)=POLE1(IU+2*(JLEV-1)+1,IPOLE)
            PV(IR,JLEV)=POLE1(IV+2*(JLEV-1)  ,IPOLE)
            PV(II,JLEV)=POLE1(IV+2*(JLEV-1)+1,IPOLE)
          ENDDO

!*       3.2      U AND V - EAST-WEST DERIVATIVE
          IF(LUVDER.AND.LDDERR) THEN
            IM=0
            IR=IST+2*IM
            II=IR+1
            IU=4*NFLEVL+1
            IV=6*NFLEVL+1
            DO JLEV=1,NFLEVL
              PUL(IR,JLEV)=POLE0(IU+2*(JLEV-1)  ,IPOLE)
              PUL(II,JLEV)=POLE0(IU+2*(JLEV-1)+1,IPOLE)
              PVL(IR,JLEV)=POLE0(IV+2*(JLEV-1)  ,IPOLE)
              PVL(II,JLEV)=POLE0(IV+2*(JLEV-1)+1,IPOLE)
            ENDDO

            IM=2
            IR=IST+2*IM
            II=IR+1
            IU=1
            IV=2*NFLEVL+1
            DO JLEV=1,NFLEVL
              PUL(IR,JLEV)=POLE2(IU+2*(JLEV-1)  ,IPOLE)
              PUL(II,JLEV)=POLE2(IU+2*(JLEV-1)+1,IPOLE)
              PVL(IR,JLEV)=POLE2(IV+2*(JLEV-1)  ,IPOLE)
              PVL(II,JLEV)=POLE2(IV+2*(JLEV-1)+1,IPOLE)
            ENDDO
          ENDIF

!*       3.3      THERMODYNAMIC VARIABLES -  EAST-WEST DERIVATIVE
          IM=1
          IR=IST+2*IM
          II=IR+1
          IF(LADER.AND.LDDERR) THEN
            IF(LGRAQ) THEN
              IFTHER=NFTHER
            ELSE
              IFTHER=MIN(1,NFTHER)
            ENDIF
            DO JV=1,IFTHER
              IA=2*NFLEVL*2+2*NPSP+NFPASS*2*NFLEVL+(JV-1)*2*NFLEVL+1
              DO JLEV=1,NFLEVL
                PHVL(IR,JLEV,JV)=POLE1(IA  +2*(JLEV-1)  ,IPOLE)
                PHVL(II,JLEV,JV)=POLE1(IA  +2*(JLEV-1)+1,IPOLE)
              ENDDO
            ENDDO

!*       3.4      PASSIV SCALAR VARIABLES -  EAST-WEST DERIVATIVE
            DO JV=1,NFPASS
              IA=4*NFLEVL*2+2*NPSP+(JV-1)*2*NFLEVL+1
              DO JLEV=1,NFLEVL
                PSVL(IR,JLEV,JV)=POLE1(IA  +2*(JLEV-1)  ,IPOLE)
                PSVL(II,JLEV,JV)=POLE1(IA  +2*(JLEV-1)+1,IPOLE)
              ENDDO
            ENDDO

!*       3.5      SURFACE PRESSURE -  EAST-WEST DERIVATIVE

            IF(NPSP.EQ.1) THEN
              IA=4*NFLEVL+1
              PSPL(IR)=POLE1(IA               ,IPOLE)
              PSPL(II)=POLE1(IA             +1,IPOLE)
            ENDIF

!*       3.6      THERMODYNAMIC VARIABLES -  NORTH-SOUTH DERIVATIVE
            DO JV=1,IFTHER
              IA=2*NFLEVL*2+4*NPSP+4*NFLEVL*NFPASS+2*NFLEVL*NFTHER+
     &         2*NFLEVL*(JV-1)+1
              DO JLEV=1,NFLEVL
                PHVM(IR,JLEV,JV)=POLE1(IA  +2*(JLEV-1)  ,IPOLE)
                PHVM(II,JLEV,JV)=POLE1(IA  +2*(JLEV-1)+1,IPOLE)
              ENDDO
            ENDDO

!*       3.7      PASSIV SCALAR VARIABLES -  NORTH-SOUTH DERIVATIVE
            DO JV=1,NFPASS
              IA=2*NFLEVL*2+4*NPSP+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+
     &         2*NFLEVL*(JV-1)+1
              DO JLEV=1,NFLEVL
                PSVM(IR,JLEV,JV)=POLE1(IA  +2*(JLEV-1)  ,IPOLE)
                PSVM(II,JLEV,JV)=POLE1(IA  +2*(JLEV-1)+1,IPOLE)
              ENDDO
            ENDDO

!*       3.8      SURFACE PRESSURE -  NORTH-SOUTH DERIVATIVE

            IF(NPSP.EQ.1) THEN
              IA=4*NFLEVL+2*NPSP+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+1
              PSPM(IR)=POLE1(IA               ,IPOLE)
              PSPM(II)=POLE1(IA             +1,IPOLE)
            ENDIF
          ENDIF
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2GTP
