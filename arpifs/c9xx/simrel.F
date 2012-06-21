      SUBROUTINE SIMREL(KINDIC,KN,PX,PF,PG,KITER)

!**** *SIMREL*

!     PURPOSE.
!     --------

!       External of the minimisation routine *M1GC2* : calculates the function
!     and its gradient.

!**   INTERFACE.
!     ----------

!     *CALL* *SIMREL(KINDIC,KN,PX,PF,PG.KITER)*

!         *KINDIC* - Unused
!         *KN*     - Size of the argument (input)
!         *PX*     - Argument (input)
!         *PF*     - Value of the function
!         *PG*     - Value of the gradient
!          KITER   - iteration index

!     METHOD.
!     -------

!       Transforms into grid point , calculates over the grid the quadratic
!     function and its derivatives, then returns to spectral coefficients.

!     EXTERNALS.
!     ----------

!           REESPESM
!           SPEREESM
!           EREESPESM
!           ESPEREESM

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!         Modified (93-08-26) by Y.Bouteloup : New cost function
!                                              Controled by LNEWORO
!         Modified by R. EL Khatib : 94-03-08 comdecks YOMCLA and PTRSPOR
!         Modified by P. Le Moigne : 95-01-18 new cost function
!                                             controled by LNEWORO2
!         Modified by L.Isaksen    : 95-06-06 Reordering of spectral arrays
!         Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout
!         Modified by P. Le Moigne : 95-11-27 No reordering of spectral arrays
!                                    in LAM case.
!         Modified by F. Bouttier  : 96-05-30 add KITER argument
!         Modified by D. Giard    : 97-12-15 , call to EREESPESM


      USE YOMDIM   , ONLY : NDGL     ,NSEFRE   ,NSPEC2
      USE PTRSPOR  , ONLY : XREV     ,XPDS
      USE YOMCLA   , ONLY : HDIM     ,QPOWER   ,QCONST   ,LNEWORO  ,
     &            LNEWORO2
      USE YOMLEG   , ONLY : RW
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMCT0   , ONLY : LELAM
      USE YOMLAP   , ONLY : NSPINDX

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KITER
      REAL ZS(NBDYSZ)

!     REAL PX(KN),PG(KN)
      REAL PX(NSEFRE),PG(NSEFRE)
      REAL PX1(NSPEC2),PG1(NSPEC2)

!     ------------------------------------------------------------------

!*    1. SPECTRAL - GRID POINT TRANSFORM OF THE ARGUMENT
!        -----------------------------------------------

      IF (LELAM) THEN
        CALL ESPEREESM(1,1,PX,ZS)
      ELSE
        CALL SPREORD(1,PX,PX1)
        CALL SPEREESM(1,1,PX1,ZS,.FALSE.)
      ENDIF

!     ------------------------------------------------------------------

!*    2. CALCULATION OF THE FUNCTION AND ITS GRADIENT.
!        ---------------------------------------------

      PF = 0.
      IF (LNEWORO) THEN
        DO JK=1,NDGL
          DO JI=1,NLOEN(JK)
            PF=PF+(ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))/HDIM)
     &       **XPDS(JI+NSTAGP(JK))
     &       * RW(JK)/REAL(NLOEN(JK))
            ZS(JI+NSTAGP(JK))=XPDS(JI+NSTAGP(JK))*
     &       (ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))*
     &       (ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))/HDIM)**
     &       (XPDS(JI+NSTAGP(JK))-2.)
     &       /HDIM**2

          ENDDO
        ENDDO

      ELSEIF (LNEWORO2) THEN
        ZCST=QCONST**QPOWER
        DO JK=1,NDGL
          DO JI=1,NLOEN(JK)
            PFDIF=XPDS(JI+NSTAGP(JK))*
     &       (ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**2
     &       +ZCST*ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**QPOWER
            PF=PF+PFDIF*RW(JK)/REAL(NLOEN(JK))
            ZS(JI+NSTAGP(JK))=2.*XPDS(JI+NSTAGP(JK))*
     &       (ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))
     &       +ZCST*QPOWER*(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))
     &       * ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**( QPOWER - 
     &  2. )
          ENDDO
        ENDDO

      ELSE
        DO JK=1,NDGL
          DO JI=1,NLOEN(JK)
            PF=PF+XPDS(JI+NSTAGP(JK))*
     &       (ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**2*RW(JK)
     &       /REAL(NLOEN(JK))
            ZS(JI+NSTAGP(JK))=2.*XPDS(JI+NSTAGP(JK))*
     &       (ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*    3. GRID POINT - SPECTRAL TRANSFORM OF THE GRADIENT
!        -----------------------------------------------


      IF (LELAM) THEN
        CALL EREESPESM(1,1,PG,ZS)
      ELSE
        CALL REESPESM(1,1,PG1,ZS)
        DO JSP=1,NSEFRE
          PG(JSP)=PG1(NSPINDX(JSP))
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE SIMREL
