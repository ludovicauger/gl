      SUBROUTINE SUTRIC


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG   ,NSMAX
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL
      USE YOMCST   , ONLY : RD       ,RKAPPA
      USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIRDEL   ,SITRICA  ,
     &            SITRICB  ,SITRICC  ,TDT      ,BETADT   ,SIPR     ,
     &            SITR     ,VESL     ,XIDT
      USE YOMLAP   , ONLY : RLAPDI
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *SUTRIC*   - Initialize the solver of the Helmholz equation

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit, in simple cases (for which
!                 horizontal wavenumbers are independent)

!**   Interface.
!     ----------
!        *CALL* *SUTRIC

!        Explicit arguments :
!        --------------------
!        KSTEP: step number

!        Implicit arguments :
!        --------------------
!        COMMON YOMDYN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!          None.
!          Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        CLIVE TEMPERTON (MAY 1996)

!     Modifications.
!     --------------
!        C. Temperton 97-02-24: modified first timestep when XIDT>0

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!      ----------------------------------------------------------------

      WRITE(NULOUT,*) ' SUTRIC: COMPUTES HELMHOLTZ EQUATION OPERATOR'
     &                  ,' IN SIMPLE CASE OF SEMI-IMPLICIT SCHEME'

      IF (LSLAG) THEN
        IF (LTWOTL) THEN
          ZBETADT=(1.+VESL)*(1.+XIDT)
        ELSE
          ZBETADT=(1.+VESL)*BETADT
        ENDIF
      ELSE
        ZBETADT=BETADT
      ENDIF

      ZFAC=RD*SITR*(0.5*ZBETADT*TDT)**2

!*       1.    COMPUTE ENTRIES OF TRIDIAGONAL MATRICES
!              ---------------------------------------


      ZB=ZFAC*RKAPPA*(SIRDEL(1)*SIALPH(1)*SIALPH(1)
     &                +SIRDEL(2)*(SIALPH(2)-SILNPR(2))**2)
      ZC=ZFAC*RKAPPA*SIRDEL(2)*SIALPH(2)*(SIALPH(2)-SILNPR(2))

      DO JN=1,NSMAX
        SITRICA(JN,1)=0.0
        SITRICB(JN,1)=SIRDEL(1)+SIRDEL(2)-RLAPDI(JN)*ZB
        SITRICC(JN,1)=-SIRDEL(2)+RLAPDI(JN)*ZC
      ENDDO

      DO JLEV=2,NFLEVG-1

        ZA=ZFAC*RKAPPA*SIRDEL(JLEV)*SIALPH(JLEV)*
     &                (SIALPH(JLEV)-SILNPR(JLEV))
        ZB=ZFAC*RKAPPA*(SIRDEL(JLEV)*SIALPH(JLEV)*SIALPH(JLEV)
     &         +SIRDEL(JLEV+1)*(SIALPH(JLEV+1)-SILNPR(JLEV+1))**2)
        ZC=ZFAC*RKAPPA*SIRDEL(JLEV+1)*SIALPH(JLEV+1)*
     &                (SIALPH(JLEV+1)-SILNPR(JLEV+1))

        DO JN=1,NSMAX
          SITRICA(JN,JLEV)=-SIRDEL(JLEV)+RLAPDI(JN)*ZA
          SITRICB(JN,JLEV)=SIRDEL(JLEV)+SIRDEL(JLEV+1)-RLAPDI(JN)*ZB
          SITRICC(JN,JLEV)=-SIRDEL(JLEV+1)+RLAPDI(JN)*ZC
        ENDDO

      ENDDO

      ZA=ZFAC*RKAPPA*SIRDEL(NFLEV)*SIALPH(NFLEV)*
     &                (SIALPH(NFLEV)-SILNPR(NFLEV))
      ZB=ZFAC*(RKAPPA*SIRDEL(NFLEV)*SIALPH(NFLEV)*SIALPH(NFLEV)
     &                +1.0/SIPR)

      DO JN=1,NSMAX
        SITRICA(JN,NFLEVG)=-SIRDEL(NFLEVG)+RLAPDI(JN)*ZA
        SITRICB(JN,NFLEVG)=SIRDEL(NFLEVG)-RLAPDI(JN)*ZB
        SITRICC(JN,NFLEVG)=0.0
      ENDDO


!*       2.    COMPUTE COEFFS TO SOLVE TRIDIAGONAL SYSTEMS
!              -------------------------------------------


      DO JN=1,NSMAX
        SITRICB(JN,1)=1.0/SITRICB(JN,1)
        SITRICC(JN,1)=-SITRICC(JN,1)*SITRICB(JN,1)
      ENDDO

      DO JLEV=2,NFLEVG

        DO JN=1,NSMAX
          SITRICB(JN,JLEV)=
     &      1.0/(SITRICB(JN,JLEV)+SITRICA(JN,JLEV)*SITRICC(JN,JLEV-1))
          SITRICC(JN,JLEV)=-SITRICC(JN,JLEV)*SITRICB(JN,JLEV)
        ENDDO

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUTRIC
