      SUBROUTINE TRICSI(PD,PX,PCA,PCB,PCC,PRDELP,KSPSTA,KSPEND)


      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMLAP   , ONLY : NVALUE

#ifdef DOC

!**** *TRICSI*   - Solve the semi-implicit Helmholtz equation

!     Purpose.    Solve the semi-implicit Helmholtz equation
!     --------    in simple cases (for which
!                 horizontal wavenumbers are independent)

!**   Interface.
!     ----------
!        *CALL* *TRICSI(PD,PX,PCA,PCB,PCC,PRDELP,KSPSTA,KSPEND)

!        Explicit arguments :
!        --------------------
!        PD          - solution vectors                    (output)
!        PX          - right-hand side vectors             (input)
!        PCA,PCB,PCC - precalculated help arrays           (input)
!        PRDELP      - inverse of reference (delta p)      (input)
!        KSPSTA      - first columns treated               (input)
!        KSPEND      - last  columns treated               (input)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!          None.
!          Called by SPC.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        CLIVE TEMPERTON (MAY 1996)

!     Modifications.
!     --------------
!      L. Isaksen :  96-12-12  Adapted for Message Passing

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!     OUTPUT:
      REAL PD(NFLEVG,KSPSTA:KSPEND)
!     INPUT:
      REAL PX(NFLEVG,KSPSTA:KSPEND)
      REAL PCA(NSMAX,NFLEVG)
      REAL PCB(NSMAX,NFLEVG)
      REAL PCC(NSMAX,NFLEVG)
      REAL PRDELP(NFLEVG)

!     ------------------------------------------------------------------

      DO JSP=KSPSTA,KSPEND
        PD(1,JSP)=PCB(NVALUE(JSP),1)*(PX(1,JSP)-PX(2,JSP))
      ENDDO

      DO JLEV=2,NFLEVG-1
!DIR$ IVDEP
        DO JSP=KSPSTA,KSPEND
          IN=NVALUE(JSP)
          PD(JLEV,JSP)=PCB(IN,JLEV)*(PX(JLEV,JSP)-PX(JLEV+1,JSP)
     &                   -PCA(IN,JLEV)*PD(JLEV-1,JSP))
        ENDDO
      ENDDO

!DIR$ IVDEP
      DO JSP=KSPSTA,KSPEND
        IN=NVALUE(JSP)
        PD(NFLEVG,JSP)=PCB(IN,NFLEVG)*(PX(NFLEVG,JSP)
     &                   -PCA(IN,NFLEVG)*PD(NFLEVG-1,JSP))
      ENDDO

      DO JLEV=NFLEVG-1,1,-1
!DIR$ IVDEP
        DO JSP=KSPSTA,KSPEND
          IN=NVALUE(JSP)
          PD(JLEV,JSP)=PD(JLEV,JSP)+PCC(IN,JLEV)*PD(JLEV+1,JSP)
          PD(JLEV+1,JSP)=
     &         PRDELP(JLEV+1)*(PD(JLEV+1,JSP)-PD(JLEV,JSP))
        ENDDO

      ENDDO

      DO JSP=KSPSTA,KSPEND
        PD(1,JSP)=PRDELP(1)*PD(1,JSP)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE TRICSI
