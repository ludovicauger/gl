      SUBROUTINE CALINCWSM
!****--------------------------------------------------------------------------
!****   CALINCWSM : LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****   ---------   
!****     Auteur :      D. GIARD 09/96
!****--------------------------------------------------------------------------

!  BUT : LECTURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE :  CHIEN et routines d'utilisation des fichiers LFI
!  ---------------------

!  MODIFICATIONS :
!  -------------
!     E. BAZILE   01/97  Lecture du biais moyen de temperature et d'humidite
!     F.Taillefer 02/98  utilisation GPPBUF pour stocker les champs lus
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - LRPOLE removed from YOMCT0 and 'CALL CHIEN'.
!      - LLPOLE renamed into LLFICP.
!      - ZREAL can still contain or not polar values according to LLFICP
!        after reading the ARPEGE files, but these polar values are removed
!        before calling INCGPF (where the non polar values have to be stored
!        from elements 1 to NGPTOTG).
!    R. El Khatib 98-12-15 : break away from poles in INCGPF
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX    ,NDGSAL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LELAM    ,
     &            LIOGPP
      USE YOMDPHY  , ONLY : NGP      ,NVCAN
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00     ,NGPTOTG
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : CCANRI   ,NFLDPTP
      USE QACVEG   , ONLY : NLISSEW
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL (L)

      INTEGER IDATEF(11)
      CHARACTER CLNOMF*16,CLMESS(3)*40
!     * Pour le moment on laisse la premiere dimension de ZREAL a NDLON*(NDGL+2)
!       par coherence avec INCGPF, mais la dimension utile est:
!       - NLOEN(1)+NLOEN(NDGL)+NGPTOTG s'il y a des poles dans le fichier lu.
!       - NGPTOTG s'il n'y a pas de poles dans le fichier lu.
      REAL ZREAL(NDLON*(NDGL+2),5)
!     * ZREALTMP ne sert que s'il y a des poles dans le fichier de lecture.
      REAL ZREALTMP(NGPTOTG,5)

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

      IREP = 0
      IARP = 3
      ILEN = 0
      IPOS = 0
      IUNIT= 64 
      IFLDL= 0
      ZREAL(:,:)=0.

      LLFILE=.FALSE.
      LLFICP=.FALSE.

      CLNOMF='ICMSH'//CNMEXP(1:4)//'LISSE  '
      CLMESS(1)=' CHAMP 1 MANQUANT - PAS DE LISSAGE'
      CLMESS(2)=' CHAMP 2 MANQUANT - PAS DE LISSAGE'
      CLMESS(3)=' CHAMP 3 MANQUANT - PAS DE LISSAGE'

! nombre de champs pour ISBA
      IFLD=5
! position dans le buffer GPPBUF parmi les champs speciaux pour CANARI
      ISBA=NVCAN-IFLD+1
! adresse dans GPPBUF
      IBUF=MCANRI0+ISBA-1

!**----------------------------------------------------------------------------
!**   2.    Ouverture du fichier.
!**         --------------------

!*    2.1.  Ouverture du fichier 

      WRITE(NULOUT,*) ' LISSAGE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      INQUIRE(FILE=CLNOMF,EXIST=LLFILE)
      IF ( .NOT. LLFILE ) THEN
        WRITE(NULOUT,*) ' FICHIER D INCREMENTS ABSENT - PAS DE LISSAGE'
        RETURN
      ENDIF
      WRITE(NULOUT,*) ' OUVERTURE DU FICHIER D INCREMENTS'
 
      CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,1,
     &            IARP,IARI,'CADRE ISBA      ')

!*    2.2.  Test de la geometrie 

      IF ( .NOT.LELAM )  THEN
        CALL CHIEN('CADRE ISBA      ',NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &             NDGL,NDLON,NLOEN,NMEN,ZGAUSS,NHTYP,NFLEV,VP00,VALH,
     &             VBH,NQUAD,-1,NDGSA,NDGEN,1.E-7,LLFICP,NULOUT)
      ELSE
        CALL CCHIEN('CADRE ISBA      ',IUNIT,-1)
        LLFICP= .FALSE.
      ENDIF

      IF ( LLFICP ) THEN
        WRITE(NULOUT,*) ' POINTS AUX POLES PRESENTS DANS LE FICHIER '
      ELSE
        WRITE(NULOUT,*) ' POINTS AUX POLES ABSENTS DANS LE FICHIER !'
      ENDIF

!*    2.3.  Test date

      CALL FADIES(IREP,IUNIT,IDATEF)
      IDATF = IDATEF(1)*10000 + IDATEF(2)*100 + IDATEF(3)
      IRESF = IDATEF(4)*100 + IDATEF(5)
      WRITE(NULOUT,*) '  DATE INCREMENTS : ',IDATF
      WRITE(NULOUT,*) '  DATE ANALYSE    : ',NDATGU
      WRITE(NULOUT,*) '  RESEAU INCREMENTS : ',IRESF
      WRITE(NULOUT,*) '  RESEAU ANALYSE    : ',NRESGU
      IF ( IDATF.NE.NDATGU .OR. IRESF.NE.NRESGU ) THEN
        WRITE(NULOUT,*) ' DATE DES INCREMENTS ERRONEE : PAS DE LISSAGE'
        CALL FAIRME(IREP,IUNIT,'UNKNOWN')
        RETURN  
      ENDIF 

!**----------------------------------------------------------------------------
!**   3.    Lecture des increments.
!**         ----------------------

      WRITE(NULOUT,*) ' LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      NLISSEW=0

      DO J = 1 , 3
        ILEC=ISBA-1+J
        CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN
          NLISSEW=NLISSEW+1
          CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                ZREAL(1,J),.FALSE.)
          IFLDL=IFLDL+1
        ELSE
          WRITE(NULOUT,*) CLMESS(J)
        ENDIF
      ENDDO

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen de temperature.
!**         -------------------------------------------

      WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE T2M'

      ILEC=ILEC+1
      CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
      IF ( ILEN.GT.0 ) THEN
        CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &              ZREAL(1,4),.FALSE.)
        IFLDL=IFLDL+1
      ELSE
        WRITE(NULOUT,*) 'PAS INCREMENT DE TEMPERATURE'
      ENDIF

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen d'humidite.
!**         ---------------------------------------

      WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE Hu2M'

      ILEC=ILEC+1
      CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
      IF ( ILEN.GT.0 ) THEN
        CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &              ZREAL(1,5),.FALSE.)
        IFLDL=IFLDL+1
      ELSE
        WRITE(NULOUT,*) 'PAS INCREMENT D HUMIDITE'
      ENDIF

!**----------------------------------------------------------------------------
!**   5.    Ecriture dans le buffer des champs point de grille.
!**         --------------------------------------------------

      CALL FAIRME(IREP,IUNIT,'UNKNOWN')

      IF (IFLDL.NE.0) THEN
!       * Si LLFICP=T ZREAL contient des valeurs polaires qu'il faut supprimer,
!         et il faut y ranger les valeurs non polaires a partir de l'element 1.
        IF (LLFICP) THEN
          DO JF=1,IFLD
           ZREALTMP(1:NGPTOTG,JF)=ZREAL(NLOEN(1)+1:NLOEN(1)+NGPTOTG,JF)
          ENDDO
        ENDIF
        CALL INCGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &              GPPBUF,NLENGPPB,NSTAGPPB(NDGSAL),NFLDPTP,
     &              IBUF,NPCKFGP,NEXPBGP,ZREALTMP)
      ENDIF

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALINCWSM
