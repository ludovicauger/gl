      SUBROUTINE SC2FSC(KGL1,KGL2,LDDERR,PU,PV,PHV,PSV,PSP,
     &                  PHVM,PSVM,PSPM,PUL,PVL,PHVL,PSVL,PSPL)

!**** *SC2FSC* - Division by a*cos(theta), east-west derivatives

!     Purpose.
!     --------
!        In Fourier space divide u and v and all north-south
!        derivatives by a*cos(theta). Also compute east-west derivatives
!        of u,v,thermodynamic, passiv scalar variables and surface
!        pressure.

!**   Interface.
!     ----------
!        CALL SC2FSC(..)

!        Explicit arguments :  KGL1   - first latitude
!        --------------------  KGL2   - last latitude
!                              LDDERR - derivatives requested or not
!                              PU     - u-wind                  (input/output)
!                              PV     - v-wind                  (input/output)
!                              PHV    - thermodynamic variables  (input)
!                              PSV    - passive scalar variables (input)
!                              PSP    - surface pressure variable (input)
!                              ...M   - north/south derivatives (input/output)
!                              ...L   - east/west deirivatives  (output)

!        Implicit arguments :  RACTHE (YOMLAP) - 1./(a*cos(theta))
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20 (From LTFOU1)
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NPROMAG  ,
     &            LGRAQ    ,LADER    ,LUVDER
      USE YOMLEG   , ONLY : RACTHE
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : NMEN
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMMP    , ONLY : MYSETW   ,NPTRLS   ,NPSP

      IMPLICIT LOGICAL (L)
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

      IF (LMESSP) THEN
        IGLOFF=NPTRLS(MYSETW)-KGL1
      ELSE
        IGLOFF=0
      ENDIF 


!*       1.    DIVIDE U V AND N-S DERIVATIVES BY A*COS(THETA)
!              ----------------------------------------------

      DO JGL=KGL1,KGL2

!*       1.1      U AND V.

        DO JLEV=1,NFLEVL
          DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
            PU(JLON,JLEV)=PU(JLON,JLEV)*RACTHE(JGL+IGLOFF)
            PV(JLON,JLEV)=PV(JLON,JLEV)*RACTHE(JGL+IGLOFF)
          ENDDO
        ENDDO

!*       1.2   SURFACE PRESSURE.

        IF(LADER.AND.LDDERR)THEN

          IF (NPSP.EQ.1) THEN
            DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
              PSPM(JLON)=PSPM(JLON)*RACTHE(JGL+IGLOFF)
            ENDDO
          ENDIF

!*       1.3   PASSIV SCALAR VARIABLES.

          DO JV=1,NFPASS
            DO JLEV=1,NFLEVL
              DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
                PSVM(JLON,JLEV,JV)=PSVM(JLON,JLEV,JV)*RACTHE(JGL+IGLOFF)
              ENDDO
            ENDDO
          ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

          IF(LGRAQ) THEN
            IFTHER=NFTHER
          ELSE
            IFTHER=MIN(1,NFTHER)
          ENDIF
          DO JV=1,IFTHER
            DO JLEV=1,NFLEVL
              DO JLON=NSTABUF(JGL)+1,NSTABUF(JGL)+2*(NMEN(JGL)+1)
                PHVM(JLON,JLEV,JV)=PHVM(JLON,JLEV,JV)*RACTHE(JGL+IGLOFF)
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!*       2.    EAST-WEST DERIVATIVES
!              ---------------------

        IF(LUVDER.AND.LDDERR)THEN

!*       2.1      U AND V.

          DO JM=0,NMEN(JGL)
            IR=NSTABUF(JGL)+2*JM+1
            II=IR+1
            DO JLEV=1,NFLEVL
              PUL(IR,JLEV)=-JM*PU(II,JLEV)*RACTHE(JGL+IGLOFF)
              PUL(II,JLEV)= JM*PU(IR,JLEV)*RACTHE(JGL+IGLOFF)
              PVL(IR,JLEV)=-JM*PV(II,JLEV)*RACTHE(JGL+IGLOFF)
              PVL(II,JLEV)= JM*PV(IR,JLEV)*RACTHE(JGL+IGLOFF)
            ENDDO
          ENDDO
        ENDIF

!*       2.2   SURFACE PRESSURE.

        IF(LADER.AND.LDDERR)THEN

          IF (NPSP.EQ.1) THEN
            DO JM=0,NMEN(JGL)
              IR=NSTABUF(JGL)+2*JM+1
              II=IR+1
              PSPL(IR)=-JM*PSP(II)*RACTHE(JGL+IGLOFF)
              PSPL(II)= JM*PSP(IR)*RACTHE(JGL+IGLOFF)
            ENDDO
          ENDIF

!*       2.3   PASSIV SCALAR VARIABLES.

          DO JV=1,NFPASS
            DO JM=0,NMEN(JGL)
              IR=NSTABUF(JGL)+2*JM+1
              II=IR+1
              DO JLEV=1,NFLEVL
                PSVL(IR,JLEV,JV)=-JM*PSV(II,JLEV,JV)*RACTHE(JGL+IGLOFF)
                PSVL(II,JLEV,JV)= JM*PSV(IR,JLEV,JV)*RACTHE(JGL+IGLOFF)
              ENDDO
            ENDDO
          ENDDO

!*       2.4   THERMO-DYNAMIC VARIABLES.

          IF(LGRAQ) THEN
            IFTHER=NFTHER
          ELSE
            IFTHER=MIN(1,NFTHER)
          ENDIF
          DO JV=1,IFTHER
            DO JM=0,NMEN(JGL)
              IR=NSTABUF(JGL)+2*JM+1
              II=IR+1
              DO JLEV=1,NFLEVL
                PHVL(IR,JLEV,JV)=-JM*PHV(II,JLEV,JV)*RACTHE(JGL+IGLOFF)
                PHVL(II,JLEV,JV)= JM*PHV(IR,JLEV,JV)*RACTHE(JGL+IGLOFF)
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*       2.5   END OF MAIN LOOP OVER LATITUDES

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2FSC
