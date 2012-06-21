      SUBROUTINE ZODIF0(KFLEV,KGL1,KGL2)


      USE YOMZDI   , ONLY : AZDIFCQ  ,AZDIFCS  ,AZDIFTQ  ,AZDIFTS  ,
     &            AZFPLCL  ,AZFPLCN  ,AZFPLSL  ,AZFPLSN  ,AZFRSO   ,
     &            AZFRTH   ,AZSTRCU  ,AZSTRCV  ,AZSTRDU  ,AZSTRDV  ,
     &            AZSTRTU  ,AZSTRTV  ,AZFCQNG  ,AZFCHOZ  ,AZFHP    ,
     &            AZFDIS   ,AZSTRMU  ,AZSTRMV  ,AZFRMH   ,AZIGM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMGC    , ONLY : GM

#ifdef DOC

!**** *ZODIF0* - ZONAL DIAGNOSTICS OF PHYSICAL FLUXES: INITIAL SET TO 0.
!                + ZONAL AVERAGE OF (1/MAP FACTOR)**2

!     Purpose. ZONAL DIAGNOSTICS OF PHYSICAL FLUXES: INITIAL SET TO 0.
!     --------  + ZONAL AVERAGE OF (1/MAP FACTOR)**2

!**   Interface.
!     ----------
!        *CALL* *ZODIF0(KFLEV,KGL1,KGL2)

!        Explicit arguments :
!        --------------------

!       KFLEV                  - NUMBER OF MODEL LEVELS               (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)

!        Implicit arguments :   The grid-point arrays of the model.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by CNT4.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (EERM/CRMD).

!     Modifications.
!     --------------
!        Original : 91-01-03
!        Modified 91-06-10 by A.Lasserre-Bigorry (middle atmosphere model)
!        Modified 91-06-25 by A.Lasserre-Bigorry (ozone chemistry)
!        Modified 92-05-25 by C.Dreveton
!        Modified 93-12-31 by K. YESSAD (zonal average of map factor).
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)


!     1: ZONAL DIAGNOSTICS:


      DO JLEV=0,KFLEV
        DO JGL=KGL1,KGL2
          AZDIFCQ(JLEV,JGL)=0.
          AZDIFCS(JLEV,JGL)=0.
          AZDIFTQ(JLEV,JGL)=0.
          AZDIFTS(JLEV,JGL)=0.
          AZFCQNG(JLEV,JGL)=0.
          AZFPLCL(JLEV,JGL)=0.
          AZFPLCN(JLEV,JGL)=0.
          AZFPLSL(JLEV,JGL)=0.
          AZFPLSN(JLEV,JGL)=0.
          AZFRSO (JLEV,JGL)=0.
          AZFRTH (JLEV,JGL)=0.
          AZSTRCU(JLEV,JGL)=0.
          AZSTRCV(JLEV,JGL)=0.
          AZSTRDU(JLEV,JGL)=0.
          AZSTRDV(JLEV,JGL)=0.
          AZSTRTU(JLEV,JGL)=0.
          AZSTRTV(JLEV,JGL)=0.
          AZSTRMU(JLEV,JGL)=0.
          AZSTRMV(JLEV,JGL)=0.
          AZFRMH (JLEV,JGL)=0.
          AZFCHOZ(JLEV,JGL)=0.
          AZFHP  (JLEV,JGL)=0.
          AZFDIS (JLEV,JGL)=0.
        ENDDO
      ENDDO

      DO JGL=KGL1,KGL2
        AZIGM(JGL)=0.
        DO JLON=1,NLOEN(JGL)
          AZIGM(JGL)=AZIGM(JGL)+(1./GM(JLON+NSTAGP(JGL))**2)
        ENDDO
        AZIGM(JGL)=AZIGM(JGL)/REAL(NLOEN(JGL))
      ENDDO

      RETURN
      END SUBROUTINE ZODIF0
