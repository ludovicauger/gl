        SUBROUTINE PROLECFA(IUFD,CADRE,INLATI,INXLON,KDATE              &
     &                  ,INIVER,IGUX,ILUX,LLBON)
!
! ***** SUBROUTINE  LISANT UN FICHIER ARPEGE/ALADIN
!
!       BUT.
!      ------
!
!       CETTE SUBROUTINE LIT UN FICHIER  ALADIN OU ARPEGE
!
!
!       METHODE.
!     ------------
!
!        LECTURE DU CADRE DU FICHIER FA , DE LA DATE
!
!      REMARQUE.
!    ----------------
!
!
!
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!        lfilec,fanion,facile,faitou,lficas,lfilaf,lfinfo,lfifer,lfilas,falimu
!
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/COOPE  17/02/2006
!
!
!        MODIFICATIONS.
!        --------------
!        JMA 24/01/2007  nettoyage : REINTEGREZ FATY !!!!
!        JMA 12/11/2007  clean
!        JMA 19/11/2007  ajout niveau
!------------------------------------------------------------------
!
        USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
        IMPLICIT NONE
!                         Nb de bits pour les entiers 64 sur FA
        INTEGER(KIND=JPIM),PARAMETER  :: JPINTLEN=8

        INTEGER(KIND=JPIM),PARAMETER :: JPDBLE = 8
        INTEGER(KIND=JPIM),PARAMETER :: JPDBLR = 8
!                                Fichier d'entree

        INTEGER(KIND=JPIM) :: IUFD
        INTEGER(KIND=JPIM) :: INIMES=1
        INTEGER(KIND=JPIM) :: IBARP=1
        INTEGER(KIND=JPIM) :: IREP,IBARI,ILGA,IPOSEX
        INTEGER(KIND=JPIM) :: INLATI
        INTEGER(KIND=JPIM) :: INXLON
        INTEGER(KIND=JPIM) :: INIVER
        INTEGER(KIND=JPIM) :: IGUX
        INTEGER(KIND=JPIM) :: ILUX
        INTEGER(KIND=JPIM) :: IMAXLEV, IMAXGL, IMAXLON, IMAXTRUNC
        INTEGER(KIND=JPIM) :: JI
        LOGICAL  ::  LLNOMM, LLERFA, LLIMST, LLEXIST, LLBON
        CHARACTER (LEN=16)   :: CADRE

        INTEGER(KIND=JPIM) :: KDATE(11)
!           Interface 64 bits avec l' auxilaire  :
       INTEGER(KIND=JPINTLEN) :: IDATE_64(11)
       INTEGER(KIND=JPIM),ALLOCATABLE :: INLOPA (:), INOZPA (:)
       INTEGER(KIND=JPIM) :: ITRONC , ITYPTR
       REAL (KIND=JPDBLR) :: ZSLAPO, ZCLOPO, ZSLOPO, ZCODIL,ZREF
       REAL (KIND=JPDBLR),ALLOCATABLE :: ZSINLA(:)
       REAL (KIND=JPDBLR),ALLOCATABLE :: ZVALH(:), ZVBH(:)
       LOGICAL :: LGARD
       CHARACTER (LEN=7) :: CFILE

        CHARACTER  (LEN=24) :: CDNOM=' '

       INTEGER(KIND=JPIM) :: KULOUT=6



!       0./  TEST PRESENCE FICHIER

        WRITE(CFILE,FMT='("fort.",I2.2)') IUFD
        INQUIRE(FILE=CFILE,EXIST=LLEXIST)
        IF(.NOT.LLEXIST) THEN
        WRITE(KULOUT,*)  '   UNITE  ABSENTE       ',IUFD
        LLBON=.FALSE.
        RETURN
        ENDIF


        WRITE(KULOUT,*) ' -----------------------------'
        WRITE(KULOUT,*)  '  LECTURE UNIT         ',IUFD
        WRITE(KULOUT,*) ' -----------------------------'


!       1./RECUPERATION DU CADRE DU FICHIER ARPEGE EN ENTREE

!       1.0/ INITIALISATION
!       unite d'entree
        LLERFA=.FALSE.
        LLNOMM=.FALSE.
        LLIMST=.FALSE.


!      INIMES et le CALL LFIDEB sont necessaires pour debugger LFI/et LFA
!        INIMES=2
!        CALL LFIDEB(.TRUE.)

!       1.1/ OUVERTURE DU FICHIER ARPEGE  AROME

        CALL FAITOU(IREP,IUFD,LLNOMM,CDNOM,'UNKNOWN',LLERFA,            &
     &            LLIMST,INIMES,IBARP,IBARI,CADRE)

!        Limite taille

        CALL FALIMU(IMAXLEV,IMAXTRUNC,IMAXGL,IMAXLON)
        ALLOCATE(INLOPA(IMAXGL))
        ALLOCATE(INOZPA(IMAXGL))
        ALLOCATE(ZSINLA(IMAXGL))
        ALLOCATE(ZVALH(0:IMAXLEV))
        ALLOCATE(ZVBH(0:IMAXLEV))


!       1.2/ LECTURE  ET TEST DU CADRE DU FICHIER ARPEGE
!
!          en cas de test
!          LLOUT=.TRUE.
!          CALL LFILAF(IREP,IUFD,LLOUT)

       CALL FACIES(CADRE,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,            &
     & ITRONC,INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREF,           &
     & ZVALH,ZVBH,LGARD)
!
        WRITE(KULOUT,*) "------"
        WRITE(KULOUT,*)" UNIT ",IUFD," DIMENSIONS LAT LON ",            &
     &  INLATI," ",INXLON
        WRITE(KULOUT,*)" UNIT ",IUFD," NB NIVEAUX ",INIVER
        ILUX=INLOPA(4)
        IGUX=INLOPA(6)
         WRITE(KULOUT,*) "------"

!      2 .0/ RECUPERATION DE LA DATE
!               COMME CECI POUR BIEN SE POSITIONNER AU DEBUT DES CHAMPS !

        CALL LFINFO(IREP,IUFD,'DATE-DES-DONNEES',ILGA,IPOSEX)
        IF (IREP.NE.0) THEN
                GOTO 1001
        ELSEIF (ILGA.EQ.0) THEN
                IREP=-60
                GOTO 1001
        ELSEIF (ILGA.NE.11) THEN
                IREP=-61
                GOTO 1001
        ENDIF

!                lecture date
      CALL LFILEC(IREP,IUFD,'DATE-DES-DONNEES',IDATE_64,ILGA)

        DO JI=1,11
        KDATE(JI)=INT(IDATE_64(JI))
        ENDDO

!        WRITE(KULOUT,*) '---------------------------------------'
!        WRITE(KULOUT,*) ' DATE LUE SUR LE FICHIER A TRAITER'
!        WRITE(KULOUT,*) (KDATE(JI),JI=1,11)
!        WRITE(KULOUT,*) '---------------------------------------'

        DEALLOCATE(INLOPA)
        DEALLOCATE(INOZPA)
        DEALLOCATE(ZSINLA)
        DEALLOCATE(ZVALH)
        DEALLOCATE(ZVBH)

        RETURN


1001    WRITE(KULOUT,*) ' ERREEEEEEEEEUUUUUUUUURRR FICHIER ',IUFD
        WRITE(KULOUT,*) ' IREP = ',IREP
        LLBON=.FALSE.
        ENDSUBROUTINE PROLECFA
