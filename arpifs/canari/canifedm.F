      SUBROUTINE CANIFEDM
!****-----------------------------------------------------------------------
!****   CANIFEDM : SAUVEGARDE SUR FICHIER DES ECART-TYPES D'ERREUR DU GUESS.
!****   --------
!****     Auteur :      F. TAILLEFER  14/01/93
!****-----------------------------------------------------------------------
!**    Modifications :
!**    -------------
!**         F. TAILLEFER : le fichier des statistiques assimilees est
!**            12/10/95    desormais en coordonnees spectrales (et non plus
!**                        en points de grille).
!**         D. Giard    : 97-12-15 , call to EREESPESM
!**         JF. Estrade : 97-11      CANIFE --> CANIFESM et CANIFEDM
!****-----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSEFRE   ,NSPEC2   ,
     &            NSPEC2G  ,NFLEVL   ,NDGENL
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMLUN   , ONLY : NULOUT   ,NULASS
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMMP    , ONLY : NSTA     ,NONL     ,NBSETSP  ,MYSETB   ,
     &            MYPROC   ,MYSETA   ,NPTRFLOFF
      USE YOMOP    , ONLY : NASPIO
      USE YOMMPG   , ONLY : NPOSSP
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

      IMPLICIT LOGICAL (L)

      CHARACTER *8 CLTYP(2*NFLEVG)
      INTEGER ILEV(2*NFLEVG)
      REAL ZCH1(NBDYSZ,NFLEVG), ZECH1(NSPEC2)
      REAL ZCH2(NBDYSZ,NFLEVG), ZECH2(NSPEC2)
      REAL ZSCH1(NFLSUR,NSPEC2), ZSCH2(NFLSUR,NSPEC2)
      REAL ZICH1(NFLSUR,NSPEC2), ZICH2(NFLSUR,NSPEC2)
      REAL ZSPECG(NSPEC2G,2*NFLEVG)

!**-------------------------------------------------------------------------
!**   1.    Remplissage du fichier par les champs d'ecart-types.
!**         ---------------------------------------------------

      WRITE(NULOUT,'(/,'' REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
      WRITE(NULOUT,'('' --> alimentation par ecart-types'',
     &              '' d erreur du guess'')')

!*    1.1.  Passage des champs d'ecart-type dans l'espace spectral

      IF (MYSETB.EQ.NBSETSP) THEN

        DO JN = 1 , NFLEVG
          DO JPG = 1 , NBDYSZ
            ZCH1(JPG,JN)=RSGPHI(JN,JPG)
            ZCH2(JPG,JN)=RSGHUM(JN,JPG)
          ENDDO
        ENDDO

        INUML=0
        IF ( .NOT. LELAM ) THEN
          CALL REESPESM(NFLSUR,NFLEVL,ZICH1,ZCH1)
          CALL REESPESM(NFLSUR,NFLEVL,ZICH2,ZCH2)
          DO JLEV = 1 , NFLEVG
            INUML=INUML+1
            CLTYP(INUML)='ETPPHI'
            ILEV(INUML)=JLEV
            ZECH1(:)=ZICH1(JLEV,:)
            IF (NASPIO(1,INUML).NE.MYPROC) THEN
              CALL DIWRSPE(INUML,0,JLEV,NSPEC2,ZECH1)
            ELSE
              IND=1
              DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,INUML)=ZECH1(IND)
                IND=IND+1
              ENDDO
            ENDIF
            INUML=INUML+1
            ZECH2(:)=ZICH2(JLEV,:)
            CLTYP(INUML)='ETPHU'
            ILEV(INUML)=JLEV
            IF (NASPIO(1,INUML).NE.MYPROC) THEN
              CALL DIWRSPE(INUML,0,JLEV,NSPEC2,ZECH2)
            ELSE
              IND=1
              DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,INUML)=ZECH2(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDDO
        ELSE
          CALL EREESPESM(NFLSUR,NFLEVL,ZSCH1,ZCH1)
          CALL EREESPESM(NFLSUR,NFLEVL,ZSCH2,ZCH2)
          DO JLEV = 1 , NFLEVG
            INUML=INUML+1
            ZECH1(:)=ZSCH1(JLEV,:)
            CLTYP(INUML)='ETPPHI'
            ILEV(INUML)=JLEV
            IF (NASPIO(1,INUML).NE.MYPROC) THEN
              CALL DIWRSPE(INUML,0,JLEV,NSPEC2,ZECH1)
            ELSE
              IND=1
              DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,INUML)=ZECH1(IND)
                IND=IND+1
              ENDDO
            ENDIF
            INUML=INUML+1
            ZECH2(:)=ZSCH2(JLEV,:)
            CLTYP(INUML)='ETPHU'
            ILEV(INUML)=JLEV
            IF (NASPIO(1,INUML).NE.MYPROC) THEN
              CALL DIWRSPE(INUML,0,JLEV,NSPEC2,ZECH2)
            ELSE
              IND=1
              DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
                ZSPECG(JSP,INUML)=ZECH2(IND)
                IND=IND+1
              ENDDO
            ENDIF
          ENDDO
        ENDIF

      ENDIF

      KBSOUT=INUML

!*    1.2.  Alimentation fichier apres reception des champs

      DO IFLD = 1 , KBSOUT
        IF (NASPIO(1,IFLD).EQ.MYPROC) THEN
          CALL DIWRSPE(IFLD,1,ILEV(IFLD),NSPEC2G,ZSPECG(1,IFLD))
          CALL FAIENC(IREP,NULASS,'S',ILEV(IFLD),CLTYP(IFLD),
     &                ZSPECG(1,IFLD),.TRUE.)
        ENDIF
      ENDDO

!**-------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANIFEDM
