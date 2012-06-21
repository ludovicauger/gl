      SUBROUTINE XUTRII(KS,PS,KND)

#ifdef DOC

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!  FONCTION REALISEE
!  -----------------
!  CLASSEMENT DES ADRESSES DES ELEMENTS D'UN TABLEAU DE REELS ,
!  CORRESPONDANT AU CLASSEMENT PAR ORDRE CROISSANT DES ELEMENTS DE
!  CE TABLEAU .

!  VARIABLES D'ENTREE (ARGUMENTS)
!  ------------------------------
!  INTEGER    KS    : NOMBRE D'ENTIERS A CLASSER
!  REEEL      PS(KS): CONTIENT LES ENTIERS A CLASSER

!  VARIABLES DE SORTIE (ARGUMENTS)
!  -------------------------------
!  INTEGER    KND(KS) : CONTIENT LES ADRESSES DES ELEMENTS DE IS(LS) ,
!                       DANS L'ORDRE CORRESPONDANT AU CLASSEMENT PAR
!                       ORDRE CROISSANT DES ELEMENTS DE IS(LS)


!  REFERENCES
!  ----------
!  NOM DE L'AUTEUR DU SOUS-PROGRAMME :  X.VILTART
!  DATE                              : SEPTEMBRE 85

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!  Purpose :   Ordering of indices of a real array with increasing values
!  --------    of elements

!  Arguments : KS     : number of indices to be ordered
!  ----------  PS(KS) : real array to be ordered
!              KND(KS): integer array containing ordered indices

!  References :
!  ----------
!    From XUTRII written by X.VILTART (SEPTEMBRE 85)

!%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#endif
      INTEGER       KS,KND(KS)
      REAL          PS(KS)
      LOGICAL       LLINV

      DO J=1,KS
        KND(J) = J
      ENDDO
      IS1 = KS - 1

110   CONTINUE
      LLINV = .FALSE.
      DO J=1,IS1
        IF (PS(KND(J)).GT.PS(KND(J+1))) THEN
          I = KND(J+1)
          KND(J+1) = KND(J)
          KND(J) = I
          LLINV = .TRUE.
        ENDIF
      ENDDO
      IF (LLINV) GO TO 110

      RETURN
      END SUBROUTINE XUTRII


