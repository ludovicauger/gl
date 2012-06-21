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
!         *KITER*  - iteration index

!     METHOD.
!     -------

!       Transforms into grid point , calculates over the grid the quadratic
!     function and its derivatives, then returns to spectral coefficients.

!     EXTERNALS.
!     ----------

!           REESPESM
!           SPEREESM
!           ESPERAD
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
!         Modified by D. Giard     : 97-12-15 , call to EREESPESM
!         Modified by P. Le Moigne : 98-01-26 , call to ESPERAD instead
!                                    of EREESPESM
!         Modified by D. Giard     : 98-01-30 , reordering of spectral arrays
!         98-03-17: R. EL KHATIB : SPREORD
!         Modified by P. Le Moigne : 98-09-29 , minimization parallelized.
!         Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of one dummy argument in 'CALL SPEREESM'.


      USE YOMDIM   , ONLY : NDGL     ,NSEFRE   ,NSPEC2
      USE PTRSPOR  , ONLY : XREV     ,XPDS
      USE YOMCLA   , ONLY : HDIM     ,QPOWER   ,QCONST   ,LNEWORO  ,
     &            LNEWORO2
      USE YOMLEG   , ONLY : RW
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMCT0   , ONLY : LELAM
      USE YOMLAP   , ONLY : NSPINDX
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KITER

      REAL ZS(NBDYSZ)
      TYPE (DISTRIBUTED_VECTOR),INTENT(INOUT)  :: PX
      TYPE (DISTRIBUTED_VECTOR),INTENT(OUT)    :: PG
      REAL ZX1(NSPEC2),ZG1(NSPEC2)
      REAL ZPX(NSEFRE),ZPG(NSEFRE)

!     ------------------------------------------------------------------

!*    1. SPECTRAL - GRID POINT TRANSFORM OF THE ARGUMENT
!        -----------------------------------------------

      ZPX(:)=PX
      IF (LELAM) THEN
        DO J=1,NSEFRE
          ZX1(NSPINDX(J))=ZPX(J)
        ENDDO
        CALL ESPEREESM(1,1,ZX1,ZS)
      ELSE
        CALL SPREORD(1,ZPX,ZX1,.TRUE.)
        CALL SPEREESM(1,1,ZX1,ZS)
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
     &       * ABS(ZS(JI+NSTAGP(JK))-XREV(JI+NSTAGP(JK)))**(QPOWER-2.)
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
        DO JK=1,NDGL
          DO JI=1,NLOEN(JK)
            ZS(JI+NSTAGP(JK))=ZS(JI+NSTAGP(JK))*RW(JK)/REAL(NLOEN(JK))
          ENDDO
        ENDDO
        CALL ESPERAD(1,1,ZG1,ZS,.FALSE.)
      ELSE
        CALL REESPESM(1,1,ZG1,ZS)
      ENDIF
      DO J=1,NSEFRE
        ZPG(J)=ZG1(NSPINDX(J))
      ENDDO

      PG%LOCAL(:)=ZPG(PG%LOCAL_START:PG%LOCAL_END)
      PX%LOCAL(:)=ZPX(PX%LOCAL_START:PX%LOCAL_END)

      RETURN
      END SUBROUTINE SIMREL
