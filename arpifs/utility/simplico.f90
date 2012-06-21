      SUBROUTINE SIMPLICO(KM,KSMAX,KFLEV,KFLSUR,PALPHA,PDENIM,  
     &                    PFPLUS,PFMINUS,PSIVP,PRLAPDI,PBDT2,PY,PX)

#ifdef DOC

!**** *SIMPLICO* - Resolution of the set of complex pentadiagonal systems
!                  generated in the case of implicit Coriolis terms

!     Purpose.    Resolution of a set of complex pentadiagonal systems.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SIMPLICO(KM,KSMAX,KFLEV,KFLSUR,PALPHA,PDENIM,
!                         PFPLUS,PFMINUS,PSIVP,PRLAPDI,PBDT2,PY,PX)

!        Explicit arguments :
!        --------------------
!         KM :        - Zonal wavenumber                            (input)
!         KSMAX :     - Truncation limit                            (input)
!         KFLEV :     - Number of levels                            (input)
!         KFLSUR :    - Surdimension corresponding to KFLEV         (input)
!         PALPHA :    - Help array                                  (input)
!         PDENIM :    - Help array                                  (input)
!         PFPLUS :    - Help array                                  (input)
!         PFMINUS :   - Help array                                  (input)
!         PSIVP :     - Eigenvalues of vertical structure matrix    (input)
!         PRLAPDI :   - Eigenvalues of Laplacian                    (input)
!         PBDT2 :     - (BETA*DT)**2                                (input)
!         PY:         - known vector.                               (input)
!         PX:         - unknown vector.                             (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by SPC.  

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        C. TEMPERTON 94/06/28

!     Modifications.
!     --------------
!       L. Isaksen 96-12-12 : Spectral data layout changed

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      REAL PALPHA(KM:KSMAX+1)
      REAL PDENIM(KM:KSMAX+1)
      REAL PFPLUS(KM:KSMAX+1)
      REAL PFMINUS(KM:KSMAX+1)
      REAL PSIVP(KFLEV)
      REAL PRLAPDI(0:KSMAX)
      REAL PY(KFLSUR,2,KM:KSMAX)
!     OUTPUT:
      REAL PX(KFLSUR,2,KM:KSMAX)
!     WORK ARRAY:
      REAL ZWORK(KFLSUR,2,KM:KSMAX)
!      ----------------------------------------------------------------

!*       1.    FILL IN ZERO PARTS IF NEEDED
!              ----------------------------

      IF (KM.EQ.0) THEN
        PY(:,2,KM:KSMAX)=0.0
        PX(:,1,KM)=0.0
        PX(:,2,KM:KSMAX)=0.0
      ENDIF

!     Solve "even" tridiagonal systems, then "odd" ones

      IF (KM.EQ.KSMAX) THEN
        ITIMES=1
      ELSE
        ITIMES=2
      ENDIF

      ODD_EVEN_LOOP : DO JLPAR=1,ITIMES

!       ----------------------------------------------------------------

!*       2.    FORWARD SWEEP
!              -------------

        ILO=KM+JLPAR-1
        IF (KM.EQ.0.AND.JLPAR.EQ.1) ILO=2
        ZGAM=1.0+PDENIM(ILO+1)*PFPLUS(ILO)*PFMINUS(ILO+1)
        ZDELTA=-PALPHA(ILO)+PDENIM(ILO+1)*PALPHA(ILO+1)*PFPLUS(ILO)*
     &             PFMINUS(ILO+1)
        IF (KM.EQ.0.OR.JLPAR.EQ.2) THEN
          ZGAM=ZGAM+PDENIM(ILO-1)*PFMINUS(ILO)*PFPLUS(ILO-1)
          ZDELTA=ZDELTA+PDENIM(ILO-1)*
     &              PALPHA(ILO-1)*PFMINUS(ILO)*PFPLUS(ILO-1)
        ENDIF
        ZSUPR=PDENIM(ILO+1)*PFPLUS(ILO)*PFPLUS(ILO+1)
        ZSUPI=PALPHA(ILO+1)*ZSUPR

        DO JLEV=1,KFLEV
          ZGAMMA=ZGAM-PBDT2*PSIVP(JLEV)*PRLAPDI(ILO)
          ZUNDER=1.0/(ZGAMMA*ZGAMMA+ZDELTA*ZDELTA)
          ZMU=-ZGAMMA*ZUNDER
          ZNU=ZDELTA*ZUNDER
          PX(JLEV,1,ILO)=ZMU*PY(JLEV,1,ILO)-ZNU*PY(JLEV,2,ILO)
          PX(JLEV,2,ILO)=ZNU*PY(JLEV,1,ILO)+ZMU*PY(JLEV,2,ILO)
          ZWORK(JLEV,1,ILO)=ZMU*ZSUPR-ZNU*ZSUPI
          ZWORK(JLEV,2,ILO)=ZNU*ZSUPR+ZMU*ZSUPI
        ENDDO

        DO JN=ILO+2,KSMAX,2
          ZGAM=1.0+PDENIM(JN-1)*PFMINUS(JN)*PFPLUS(JN-1)
     &            +PDENIM(JN+1)*PFPLUS(JN)*PFMINUS(JN+1)
          ZDELT=-PALPHA(JN)
     &       +PDENIM(JN-1)*PALPHA(JN-1)*PFMINUS(JN)*PFPLUS(JN-1)
     &       +PDENIM(JN+1)*PALPHA(JN+1)*PFPLUS(JN)*PFMINUS(JN+1)
          ZSUPR=PDENIM(JN+1)*PFPLUS(JN)*PFPLUS(JN+1)
          ZSUPI=PALPHA(JN+1)*ZSUPR
          ZSUBR=PDENIM(JN-1)*PFMINUS(JN-1)*PFMINUS(JN)
          ZSUBI=PALPHA(JN-1)*ZSUBR
          DO JLEV=1,KFLEV
            ZGAMMA=ZGAM-PBDT2*PSIVP(JLEV)*PRLAPDI(JN)
     &             +ZSUBR*ZWORK(JLEV,1,JN-2)-ZSUBI*ZWORK(JLEV,2,JN-2)
            ZDELTA=ZDELT+ZSUBI*ZWORK(JLEV,1,JN-2)
     &             +ZSUBR*ZWORK(JLEV,2,JN-2)
            ZUNDER=1.0/(ZGAMMA*ZGAMMA+ZDELTA*ZDELTA)
            ZMU=-ZGAMMA*ZUNDER
            ZNU=ZDELTA*ZUNDER
            ZGR=ZSUBR*PX(JLEV,1,JN-2)-ZSUBI*PX(JLEV,2,JN-2)
     &          +PY(JLEV,1,JN)
            ZGI=ZSUBI*PX(JLEV,1,JN-2)+ZSUBR*PX(JLEV,2,JN-2)
     &          +PY(JLEV,2,JN)
            PX(JLEV,1,JN)=ZMU*ZGR-ZNU*ZGI
            PX(JLEV,2,JN)=ZNU*ZGR+ZMU*ZGI
            ZWORK(JLEV,1,JN)=ZMU*ZSUPR-ZNU*ZSUPI
            ZWORK(JLEV,2,JN)=ZNU*ZSUPR+ZMU*ZSUPI
          ENDDO
        ENDDO

!       ----------------------------------------------------------------

!*       3.    BACKWARD SWEEP
!              --------------

        IHI=KSMAX-MOD(KSMAX-KM+JLPAR-1,2)
        DO JLEV=1,KFLEV
          PX(JLEV,1,IHI)=-PX(JLEV,1,IHI)
          PX(JLEV,2,IHI)=-PX(JLEV,2,IHI)
        ENDDO

        DO JN=IHI-2,ILO,-2
          DO JLEV=1,KFLEV
            ZWR=ZWORK(JLEV,1,JN)
            ZWI=ZWORK(JLEV,2,JN)
            PX(JLEV,1,JN)=ZWR*PX(JLEV,1,JN+2)-ZWI*PX(JLEV,2,JN+2)
     &                    -PX(JLEV,1,JN)
            PX(JLEV,2,JN)=ZWI*PX(JLEV,1,JN+2)+ZWR*PX(JLEV,2,JN+2)
     &                    -PX(JLEV,2,JN)
          ENDDO
        ENDDO

!     ------------------------------------------------------------------

      ENDDO ODD_EVEN_LOOP 

      RETURN
      END SUBROUTINE SIMPLICO


