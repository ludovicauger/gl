      SUBROUTINE COVGAIN(KOBTODO)

!**** *COVGAIN*  - Compute the gain matrix for the OI analysis

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVGAIN(KOBTODO: input)

!     Explicit arguments :
!     --------------------
!        KOBTODO number of observations to process

!     Implicit arguments :
!     --------------------
!        input : VKAH observation operator, VKAR obs covariances (YOMCVA)
!        output : VKWEI gain matrix (YOMCVA)

!     Method.
!     -------
!      Computes: VKWEI=(RCOVK* VKAH)/(VKAR+VKAH*RCOVK* VKAH)

!     Externals.
!     ----------
!        MXMA   MINV  BALAD

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Patrick Moll, Philippe Veyre, Francois Bouttier *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-09-25 after KLWEIA (P.Moll, P.Gauthier, P. Veyre)
!        Modified  94-09-06   F. Bouttier   update interface with BALAD
!        Modified  95-06-06   L.Isaksen    Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZINT layout
!        Modified  95-10-12   F.Veerse     add an argument to BALADS interface
!        Modified  96-04-04   L.Isaksen    add an argument to BALADS interface
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,NOBPAC   ,VBZX     ,
     &            RCOVK    ,VKAH     ,VKAR     ,VKWEI
      USE YOMCST   , ONLY : RG       ,R
      USE YOMLAP   , ONLY : NASM0    ,NSPINDX
      USE YOMKAL   , ONLY : LVERBAN
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL(L)
      INTEGER KOBTODO
      REAL ZTRA1(NVADIM,NOBPAC),ZTRA2(NOBPAC,NOBPAC)
      REAL ZTRA(2*NOBPAC)
      REAL ZINT(NBDYSZ),ZGDPT(NDLON,NDGL),ZPHI(NSPEC2)
      REAL ZVBZX(NSPEC2)

!*      1. Compute ZTRA1 = RCOVK * VKAHt = PHt
!          -----------------------------------

      CALL MXMA(RCOVK,1,NVADIM,VKAH,NOBPAC,1,
     &          ZTRA1,1,NVADIM,NVADIM,NVADIM,NOBPAC)
      IF(LVERBAN) THEN
!       write the PHt fields in z500 space
        DO JJ=1,KOBTODO
          DO JK=1,NVAFRE
            VBZX(JK)=ZTRA1(JK,JJ)
          ENDDO

!*      1.1 Rearrange from spectral control variable form to state variable form
!           --------------------------------------------------------------------

          DO JSP=1,NVAFRE
            ZVBZX(NSPINDX(JSP))=VBZX(JSP)
          ENDDO
          CALL BALADS(.FALSE.,1./RG,1,1,NUMP,
     &     NSMAX,NASM0,NSPEC2,ZVBZX,ZPHI)
          CALL SPEREESM(1,1,ZPHI,ZINT)
          DO JGL=1,NDGL
            DO JLO=1,NDLON
              ZGDPT(JLO,JGL)=ZINT(JLO+NSTAGP(JGL))
            ENDDO
          ENDDO
          CALL COVOUT(NULUSR3,' PHt matrix column        ',JJ,ZGDPT)
        ENDDO
      ENDIF

!*      2. Compute ZTRA2 = VKAH * ZTRA1 = HPHt
!          -----------------------------------

      CALL MXMA(VKAH,1,NOBPAC,ZTRA1,1,NVADIM,
     &          ZTRA2,1,NOBPAC,NOBPAC,NVADIM,NOBPAC)
      IF(LVERBAN) THEN
        WRITE(NULOUT,*) ' HPHt matrix :'
        DO JJ=1,NOBPAC
          WRITE(NULOUT,*) (ZTRA2(JJ,JK),JK=1,NOBPAC)
        ENDDO
      ENDIF

!*      3. Add VKAR and invert the result=(R+HPHt)-1
!          ----------------------------------------

      DO J1=1,NOBPAC
        DO J2=1,NOBPAC
          VKAR(J1,J2)=VKAR(J1,J2)+ZTRA2(J1,J2)
        ENDDO
      ENDDO
!       Security
      IF (KOBTODO.LT.NOBPAC) THEN
        DO J1=KOBTODO+1,NOBPAC
          VKAR(J1,J1)=1.
        ENDDO
      ENDIF
      IF(LVERBAN) THEN
        WRITE(NULOUT,*) ' HPHt+R matrix to invert :'
        DO JJ=1,NOBPAC
          WRITE(NULOUT,*) (VKAR(JJ,JK),JK=1,NOBPAC)
        ENDDO
      ENDIF
      ZEPS=100.*TINY(ZZZ)
      ZDET=0.
      CALL MINV(VKAR,NOBPAC,NOBPAC,ZTRA,ZDET,ZEPS,0,1)
!       Security
      IF (KOBTODO.LT.NOBPAC) THEN
        DO J1=KOBTODO+1,NOBPAC
          DO J2=1,NOBPAC
            VKAR(J2,J1)=0.
            VKAR(J1,J2)=0.
          ENDDO
        ENDDO
      ENDIF
      IF(LVERBAN) THEN
        WRITE(NULOUT,*) ' (HPHt+R)-1 inverted matrix :'
        DO JJ=1,NOBPAC
          WRITE(NULOUT,*) (VKAR(JJ,JK),JK=1,NOBPAC)
        ENDDO
      ENDIF

!*      4. Computation of the weight matrix VKWEI=PHt(R+HPHt)-1
!          ----------------------------------------------------
      CALL MXMA(ZTRA1,1,NVADIM,VKAR,1,NOBPAC,
     &          VKWEI,1,NVADIM,NVADIM,NOBPAC,NOBPAC)

      IF(LVERBAN) THEN
!       write the K=PHt(HPHt+R)-1 columns in z500 space
        DO JJ=1,KOBTODO
          DO JK=1,NVAFRE
            VBZX(JK)=VKWEI(JK,JJ)
          ENDDO

!*      4.1 Rearrange from spectral control variable form to state variable form
!           --------------------------------------------------------------------

          DO JSP=1,NVAFRE
            ZVBZX(NSPINDX(JSP))=VBZX(JSP)
          ENDDO
          CALL BALADS(.FALSE.,1./RG,1,1,NUMP,
     &     NSMAX,NASM0,NSPEC2,ZVBZX,ZPHI)
          CALL SPEREESM(1,1,ZPHI,ZINT)
          DO JGL=1,NDGL
            DO JLO=1,NDLON
              ZGDPT(JLO,JGL)=ZINT(JLO+NSTAGP(JGL))
            ENDDO
          ENDDO
          CALL COVOUT(NULUSR3,' Kalman gain column       ',JJ,ZGDPT)
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE COVGAIN
