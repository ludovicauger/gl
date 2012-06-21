      SUBROUTINE ZERODDH
!****
!     ------------------------------------------------------------------

!     INITIALIZING THE WORK ARRAYS
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     GOAL
!     ----
!      INITIALISING THE WORK ARRAYS IN *YOMTDDH* AT THE BEGINING
!     OF EACH TIMESTEP
!      2 OPERATIONS ARE PERFORMED
!     1- ZEROING THE INSTANTANEOUS VALUES IN HDCV1
!     2- COPY OF THE ACCUMULATED VALUES OF HDCV1 INTO HDCV0

!      LA VECTORISATION SE FAIT SELON LE CHAMP. ON NE DISTINGUE PAS
!      SELON LES NIVEAUX
!       LA COHERENCE DANS LES DIMENSIONS EST DONC CRITIQUE !
!       --------------------------------          --------

!     INPUT PARAMETERS
!     ----------------
!      NONE

!     ARGUMENTS IMPLICITES
!     --------------------
!       UNITE NULOUT
!       INDICATEURS LOGIQUES, COMMON /YOMLDDH/
!         DANS LE COMDECK * YOMMDDH * POUR LES MASQUES
!       DIMENSIONS PROPRES AUX MASQUES DIAGNOSTIQUES DDH, COMMON /DDHDIM/
!       ET DIMENSIONS POUR LES TABLEAUX DE CUMULS
!         DANS LE COMDECK * YOMTDDH * POUR LES TABLEAUX DE CUMULS
!       POINTEURS PROPRES AUX TABLEAUX DE CUMULS DDH, COMMON /POMTDDH/
!       DECLARATION DES TABLEAUX DE CUMULS

!     AUTRES ENTREES
!     --------------

!     OUTPUT
!     ------
!      INITIAL VALUES FOR EACH TIMESTEP OF ALL KPROC PLANS OF THE WORK ARRAYS
!      OF /YOMTDDH/

!     WRITTEN BY
!     ----------

!     MATS HAMRUD / PEDRO VITERBO         JAN 93

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMDDH  , ONLY : NDHIDH   ,NDHTSK   ,NDHCS    ,NDHCV    ,
     &            NDHVV    ,NDHVS    ,NDHVFS
      USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------


!*
!     ------------------------------------------------------------------
!     0.- POINTEURS DE SEPARATION VARIABLES/TENDANCES-FLUX
!       DERNIER MOT CONTENANT UNE VARIABLE VERTICALE
      IPLVAR = NDHVV*(NFLEVG+1)
!       DERNIER MOT CONTENANT UN CHAMP
      IPLFIL = NDHCV*(NFLEVG+1)

!*
!     ------------------------------------------------------------------
!     2.- ZEROING OUT THE INSTANTANEOUS VALUES

      DO JROC = 1,NDHTSK
        DO JDHI = 1, NDHIDH
          DO JCV = 1, IPLVAR
            HDCVB1(JCV,JDHI,JROC) = 0.
          ENDDO
        ENDDO
      ENDDO

      DO JROC = 1,NDHTSK
        DO JDHI = 1, NDHIDH
          DO JCV = 1, NDHVS+NDHVFS
            HDCS1(JCV,JDHI,JROC) = 0.
          ENDDO
        ENDDO
      ENDDO
!*
!     ------------------------------------------------------------------
!     3.- COPYING THE ACCUMULATED FLUXES/TENDENCIES
      DO JROC = 1,NDHTSK
        DO JDHI = 1, NDHIDH
          DO JCV = IPLVAR+1, IPLFIL
            HDCVB0(JCV,JDHI,JROC) = HDCVB1(JCV,JDHI,JROC)
          ENDDO
        ENDDO
      ENDDO

      DO JROC = 1, NDHTSK
        DO JDHI = 1, NDHIDH
          DO JCV = NDHVS+NDHVFS+1, NDHCS
            HDCS0(JCV,JDHI,JROC) = HDCS1(JCV,JDHI,JROC)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ZERODDH
