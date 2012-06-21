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
!**         D. Giard     : 97-12-15  call to EREESPE
!**         JF. Estrade  : 97-11     CANIFE --> CANIFESM et CANIFEDM
!**         F. Taillefer : 98-02     debugging pour le MP
!        Modified : 98-02-13 R. El Khatib DIWRSPE -> DIWRSPE+SPREORD
!****-----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,NSPEC2G  ,
     &            NFLEVL   ,NSEFRE
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMLUN   , ONLY : NULOUT   ,NULASS
      USE YOMMP    , ONLY : NBSETSP  ,MYSETB   ,MYPROC   ,MYSETA   ,
     &            NPTRLL
      USE YOMOP    , ONLY : NASPIO
      USE YOMMPG   , ONLY : NPOSSP
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

      IMPLICIT LOGICAL (L)

      CHARACTER *8 CLTYP(2*NFLEVG)
      INTEGER ILEV(2*NFLEVG)
      REAL ZCH1(NBDYSZ,NFLEVL), ZCH2(NBDYSZ,NFLEVL), ZECH(NSPEC2)
      REAL ZICH1(NFLSUR,NSPEC2), ZICH2(NFLSUR,NSPEC2)
      REAL ZSPECG(NSPEC2G,2*NFLEVG), ZDATA(NSEFRE)

!**-------------------------------------------------------------------------
!**   1.    Remplissage du fichier par les champs d'ecart-types.
!**         ---------------------------------------------------

      WRITE(NULOUT,'(/,'' REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
      WRITE(NULOUT,'('' --> alimentation par ecart-types'',
     &               '' d erreur du guess'')')

!*    1.1.  Passage des champs d'ecart-type dans l'espace spectral

      IF (MYSETB.EQ.NBSETSP) THEN

        DO JN = 1 , NFLEVL
          DO JPG = 1 , NBDYSZ
            ZCH1(JPG,JN)=RSGPHI(JN,JPG)
            ZCH2(JPG,JN)=RSGHUM(JN,JPG)
          ENDDO
        ENDDO

        INUML=0
        IF ( .NOT. LELAM ) THEN
          CALL REESPEDM(NFLSUR,NFLEVL,ZICH1,ZCH1)
          CALL REESPEDM(NFLSUR,NFLEVL,ZICH2,ZCH2)
        ELSE
          CALL EREESPEDM(NFLSUR,NFLEVL,ZICH1,ZCH1)
          CALL EREESPEDM(NFLSUR,NFLEVL,ZICH2,ZCH2)
        ENDIF
        DO JLEV = 1 , NFLEVL
          IJLEVG=NPTRLL(MYSETB)+JLEV-1
          INUML=INUML+1
          CLTYP(INUML)='ETPPHI'
          ILEV(INUML)=IJLEVG
          ZECH(:)=ZICH1(JLEV,:)
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,IJLEVG,NSPEC2,ZECH)
          ELSE
            IND=1
            DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
              ZSPECG(JSP,INUML)=ZECH(IND)
              IND=IND+1
            ENDDO
          ENDIF
          INUML=INUML+1
          ZECH(:)=ZICH2(JLEV,:)
          CLTYP(INUML)='ETPHU'
          ILEV(INUML)=IJLEVG
          IF (NASPIO(1,INUML).NE.MYPROC) THEN
            IOPROC=NASPIO(1,INUML)
            CALL DIWRSPE(IOPROC,INUML,0,IJLEVG,NSPEC2,ZECH)
          ELSE
            IND=1
            DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
              ZSPECG(JSP,INUML)=ZECH(IND)
              IND=IND+1
            ENDDO
          ENDIF
        ENDDO

      ENDIF

      KBSOUT=INUML

!*    1.2.  Alimentation fichier apres reception des champs

      DO JFLD = 1 , KBSOUT
        IF (NASPIO(1,JFLD).EQ.MYPROC) THEN
          IOPROC=NASPIO(1,JFLD)
          CALL DIWRSPE(IOPROC,JFLD,1,ILEV(JFLD),NSPEC2G,ZSPECG(1,JFLD))
          CALL SPREORD(1,ZDATA,ZSPECG(1,JFLD),.FALSE.)
          CALL FAIENC(IREP,NULASS,'S',ILEV(JFLD),CLTYP(JFLD),ZDATA,
     &     .TRUE.)
        ENDIF
      ENDDO

!**-------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANIFEDM
