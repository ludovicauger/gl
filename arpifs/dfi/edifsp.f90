      SUBROUTINE EDIFSP(PSPA3,PSPA2,PSPA1,
     &                  PSPB3,PSPB2,PSPB1,PSPC3,PSPC2,PSPC1)


      USE YOMDIM   , ONLY : NFLEVL   ,NFD2D    ,NFLSUR   ,NSPEC2   ,NS3D
      USE YOMCT0   , ONLY : LELAM
      USE YOMMP    , ONLY : MYSETV   ,NBSETSP

#ifdef DOC

!     PURPOSE :  Difference between spectral arrays : A <- B-C
!     -------

!     INTERFACE :
!     ---------
!       *CALL* *EDIFSP(PSPA3,PSPA2,PSPA1,PSPB3,PSPB2,PSPB1,PSPC3,PSPC2,PSPC1)*

!       Explicit arguments :
!       ------------------
!         PASPx : output (PSPBx-PCSPx)
!         PBSPx, PXSPx : input
!         PSPx3 : 3d fields
!         PSPx2 : 2d dynamical fields
!         PSPx1 : 1d fields (mean U,V)  (for ALADIN)

!       Implicit arguments : YOMCT0 (LELAM)
!       ------------------

!     EXTERNALS : None
!     ----------

!     REFERENCE : ARPEGE/ALADIN documentation
!     ---------

!     AUTHOR : D. Giard  *CNRM/GMAP*
!     ------

!     MODIFICATIONS :
!     -------------
!       Original : 93-07-26
!       Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays

!------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      REAL PSPA3(NFLSUR,NSPEC2,NS3D),PSPA2(NSPEC2,NFD2D),PSPA1(NFLEVL,2)
      REAL PSPB3(NFLSUR,NSPEC2,NS3D),PSPB2(NSPEC2,NFD2D),PSPB1(NFLEVL,2)
      REAL PSPC3(NFLSUR,NSPEC2,NS3D),PSPC2(NSPEC2,NFD2D),PSPC1(NFLEVL,2)

      IF (LELAM) THEN
        DO JK=1,NFLEVL
          PSPA1(JK,1) = PSPB1(JK,1) - PSPC1(JK,1)
          PSPA1(JK,2) = PSPB1(JK,2) - PSPC1(JK,2)
        ENDDO
      ENDIF

      IF (MYSETV .EQ. NBSETSP) THEN
        DO JF=1,NFD2D
          DO J=1,NSPEC2
            PSPA2(J,JF)= PSPB2(J,JF) - PSPC2(J,JF)
          ENDDO
        ENDDO
      ENDIF

      DO JF=1,NS3D
        DO J=1,NSPEC2
          DO JK=1,NFLEVL
            PSPA3(JK,J,JF)= PSPB3(JK,J,JF) - PSPC3(JK,J,JF)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE EDIFSP
