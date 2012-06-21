         SUBROUTINE POCHEC(CDOMT,KSEC1)
!
!        CETTE SUBROUTINE CHANGE L ECHEANCE POUR LA TMIN TMAX
!        QUI REPRESENTE UNE QUANTITE ENTRE DEUX
!          ECHEANCES CONSECUTIVES
!
!        EN ENTREE : CDOMT DOMAINE TRAITEE CAR SUIVANT LE DOMAINE
!                           LES ECHEANCES VARIENT
!        EN SORTIE : KSEC1
!                         
!
!        REMARQUE: ATTENTION aux domaines
!
!        AUTEUR : BOF copie sur Philippe Cau
!
!        DATE : 28/09/95
!
!        MODIF : 04/01/96 supression n³ modele
!                19/1/98 remodellage tableau f90
!------------------------------------------------------------------------------
!     
        IMPLICIT NONE
!	 
        CHARACTER (LEN=8) :: CDOMT	
!                       nom du domaine 
       INTEGER,DIMENSION(37) :: KSEC1
!   	    parameter for GRIB code section 1
        INTEGER :: KULOUT=6
        INTEGER :: INDIC,IECH,KIREP,JDEP,JECHE
!
!
!*
!     Cau est oblige de gerer un tableau reperant les echeances consecutives
!      ---------------------------------------------------------------------
!     7 cas de figures possibles pour les echeances ou plus ?
!
      INTEGER,DIMENSION(224) :: IRECH =(/
     &11, 0, 6,12,18,24,30,36,42,48,60,72,
     &       0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
     &10, 0, 6,12,18,24,30,36,42,48,60,
     &       0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
     & 2,0  ,6,
     &   0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
     &21,0,3,6,9,12,15,18,21,24,27,30,33,36,39,42,45,48,54,60,66,72,
     &   0,0,0,0,0,0,0,0,0,0,
     &13,0,3,6,9,12,18,24,30,36,42,48,54,60,
     &       0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
     &31,0,6,12,18,24,30,36,42,48,54,60,66,72,78,84,90,96,102,108,114,
     &   120,132,144,156,168,180,192,204,216,228,240,
     &21,0,3,6,9,12,15,18,21,24,27,30,33,36,39,42,45,48,54,60,66,72,
     &   0,0,0,0,0,0,0,0,0,0 /)
!
!
!
         IECH=KSEC1(16)
         IF(IECH.NE.0) THEN
!*
!        IDENTIFICATION DU NUMERO D ECHEANCE
!
        IF(KSEC1(13).EQ.6.OR.KSEC1(13).EQ.18)THEN
        INDIC=3
        ELSEIF(KSEC1(13).EQ.0.AND.(CDOMT.EQ.'HENORD'.
     &  OR.CDOMT.EQ.'HESUDC'.OR.CDOMT.EQ.'HESUDA'))THEN
        INDIC=1
        ELSEIF(KSEC1(13).EQ.12.AND.(CDOMT.EQ.'HENORD'.
     &  OR.CDOMT.EQ.'HESUDC'.OR.CDOMT.EQ.'HESUDA'))THEN
        INDIC=2
        ELSEIF(KSEC1(13).EQ.0.AND.CDOMT.NE.'HENORD'.
     &  AND.CDOMT.NE.'HESUDC'.AND.CDOMT.NE.'HESUDA')THEN
        INDIC=4
        ELSEIF(KSEC1(13).EQ.12.AND.CDOMT.NE.'HENORD'.
     &  AND.CDOMT.NE.'HESUDC'.AND.CDOMT.NE.'HESUDA'.
     &  AND.CDOMT.NE.'EUROC25'.AND.CDOMT.NE.'EURAT5')THEN
        INDIC=5
        ELSEIF(KSEC1(13).EQ.12.AND.(CDOMT.EQ.'EUROC25'.
     &  OR.CDOMT.EQ.'EURAT5'))THEN
        INDIC=7
         ELSE
!
!     Cau a choisi ce numero d'erreur ,il est le premier sous la main
!     --------------------------------------------------------------
!
          KIREP=-96
          GOTO 9999
          ENDIF
	  JDEP=((INDIC-1)*32)+ 1
!	  
          DO JECHE=JDEP + 1  , JDEP+ IRECH(JDEP)
           IF(KSEC1(16).EQ.IRECH(JECHE)) THEN
            KSEC1(16) = IRECH(JECHE-1)
            GOTO 170
           ENDIF
         ENDDO
!*
!          ERREUR QUANT A L'ECHEANCE PRECISEE
!          --------------------------------
!
          KIREP=-96
          GOTO 9999
        ELSE
          KIREP=-139
         GOTO 9999
!*
! ENDIF correspondant a KSEC1(17)=0
!
         ENDIF
170      CONTINUE
         KSEC1(17)= IECH
         KSEC1(18) = 2
 	 RETURN
9999     WRITE(KULOUT,*) 'ERREUR ECHEANCE ',KIREP
         RETURN 
         END
