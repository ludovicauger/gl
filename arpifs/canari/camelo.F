      SUBROUTINE CAMELO
!--------------------------------------------------------------------
!    CAMELO : Preparation des observations
!    ------
!    Auteur :    Ph. Caille   27/02/90
!--------------------------------------------------------------------

      USE YOMCMA   , ONLY : LECFIO
      USE YOMDIMO  , ONLY : NOBTOT
      USE QACTEX   , ONLY : LAEOBS
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!  Sequence d'appel : CALL CAMELO
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------   
!  Sous-programmes aval : 
!  --------------------   
!     CASTRO : selection des observations
!     CARACO : tri des observations
!     CABIYO : initialisation des ecarts-types d'erreur d'obs.
!     CALICO : saisie des ecarts-types d'erreur d'obs.
!     CAPITO : impressions recapitulatives

!  COMMON utilises : YOMCMA - YOMLUN - YOMDIMO - QACTEX
!  ---------------    
!  Modifications : Ph. Caille  05/93  passage du FOC au CMAFOC
!  -------------   Ph. Caille  03/96  passage du CMAFOC au CMAFOC
!------------------------------------------------------------------
#endif
      IMPLICIT  LOGICAL(L)

      IF ( .NOT. LAEOBS .OR. .NOT. LECFIO ) NOBTOT = 0
      IF ( .NOT. LAEOBS ) GOTO 600
      WRITE (NULOUT,701)
      IF ( .NOT. LECFIO ) GOTO 500

!--------------------------------------------------------------------
!  - 1 -  Selection des observations
!         --------------------------

      CALL CASTRO

!--------------------------------------------------------------------
!  - 2 -  Tri des observations
!         --------------------

      CALL CARACO

!--------------------------------------------------------------------
!  - 3 -  Initialisation des ecarts-types d'erreurs d'observation
!         -------------------------------------------------------

      CALL CABIYO

!--------------------------------------------------------------------
!  - 4 -  Saisie des ecarts-types d'erreurs d'observation
!         -----------------------------------------------

      CALL CALICO

!--------------------------------------------------------------------
!  - 5 -  Impressions recapitulatives
!         ---------------------------

 500  CONTINUE

      CALL CAPITO( NULOUT , LAEOBS )

      WRITE (NULOUT,702)

!------------------------------------------------------------------
!  - 6 -  Vidage du buffer de sortie
!         --------------------------

 600  CONTINUE

      CALL FLUSH( NULOUT )

!------------------------------------------------------------------
!  - 7 -  Formats
!         -------

 701  FORMAT(///,'            *******************************',
     &       '*************************************************',
     &       '************',/,12X,'*',90(' '),'*',/,'          ',
     &       '  *      C H A R G E M E N T   D E S   O B S    E',
     &       ' N    M E M O I R E    C E N T R A L E      *',/,
     &       12X,'*',90(' '),'*',/,'            ***************',
     &       '*************************************************',
     &       '****************************',//)
 702  FORMAT(//,'            *******************************',
     &       '*************************************************',
     &       '************',/,12X,'*',90(' '),'*',/,'          ',
     &       '  *                                F I N   D E   ',
     &       'C A M E L O                                 *',/,
     &       12X,'*',90(' '),'*',/,'            ***************',
     &       '*************************************************',
     &       '****************************',//)

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAMELO
