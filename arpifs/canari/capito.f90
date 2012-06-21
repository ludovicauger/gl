      SUBROUTINE CAPITO( KUNIT , LDONAO )
!--------------------------------------------------------------------
!  DK CAPITO : Impressions d'informations  sur le chargement  des
!  ---------   observations en memoire centrale
!  auteur        : Ph. Caille  04/90
!  modifications : Ph. Caille  05/93  passage du FOC au CMAFOC
!                  Ph. Caille  03/96  passage du CMAFOC au CMAFOC
!--------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP   ,JPXTIM   ,JPNBTM   ,JPXSOBT  ,
     &            JPXVAR   ,JPXAREA  ,JPNOMV   ,JPNOSV   ,JPNSMV   ,
     &            JPNSSV
      USE PARCMA   , ONLY : JPMXVAR
      USE QAPASS   , ONLY : JPNVS
      USE QAPABO   , ONLY : JPBDLO   ,JPBNLA   ,JPBNLO   ,JPBNBT
      USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,NLNDD1   ,NLNDD2   ,
     &            NLATM    ,NACTIM   ,NMXSOBT  ,NMXAREA  ,NMXOBS   ,
     &            NMXTOV   ,NMXNTV   ,NMXTIM   ,NMXOBF   ,NOBSML   ,
     &            NMXWAG   ,NMXSET   ,NMXLEN   ,NOBTOV   ,NOBNTV   ,
     &            NOBFNUM
      USE YOMCST   , ONLY : RG
      USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MPROTP   ,MNBOTP   ,
     &            MOBPNT
      USE YOMCMHDR , ONLY : NCMOTP   ,NCMSTD  
      USE YOMCMDDR , ONLY : NCD1OT   ,NCD1OD
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE QABOIT   , ONLY : MNBOBO
      USE QAETEO   , ONLY : ECTERO   ,ETEOST   ,ETEOHU
      USE QACTDO   , ONLY : LADSY1   ,LADSY2   ,LADSY3   ,LADSY4   ,
     &            LADAI1   ,LADAI2   ,LADAI3   ,LADSB1   ,LADSB2   ,
     &            LADSB3   ,LADSB4   ,LADSB5   ,LADDR1   ,LADDR2   ,
     &            LADDR3   ,LADDR4   ,LADTP1   ,LADTP2   ,LADPL1   ,
     &            LADPL2   ,LADST1   ,LADST2   ,LADST3   ,LADPB1   ,
     &            LADSC1   ,LADRA1
      USE QAOBEX   , ONLY : MNBOTL   ,NOEXLN
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE QAREF    , ONLY : REF_STAT
      USE YOMCT0   , ONLY : NPROC
      USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,MYSENDG ,MYRECVG
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGCOST

#ifdef DOC
!  But : impressions  destinees a eclairer l'utilisateur  de CAMELO
!  ---   sur le chargement des observations 

!  Sequence d'appel     : CALL CAPITO( KUNIT , LDONAO )
!  ----------------

!  Arguments d'entree   :
!  ------------------
!    KUNIT  : unite  logique du fichier sur  lequel les impressions
!             sont faites
!    LDONAO : variable logique indiquant  si le chargement des obs.
!             est demande

!  Sous-programme amont : CAMELO
!  --------------------

!  COMMON utilises      : QAOBEX   - QAETEO   - QABOIT   - QACTDO
!  ---------------        YOMCST   - YOMLUN   - YOMCMDDR - YOMOBA
!                         YOMRIP   - YOMOCTP  - YOMDIMO
!--------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      LOGICAL   LDONAO,LLMPTO(JPNOTP)
      CHARACTER CLAQUE(JPNOTP)*16,CLONE(JPNOTP)*16,CLADAT*11
      INTEGER   INOBOI(JPBNLA-2),INDJLO(JPBNLO)
      INTEGER   ZNBOTL(JPNOTP),ZNBOTP(JPNOTP),ZPROTP(JPNOTP)
      REAL ZCOMSEND(3*JPNOTP)
      REAL ZCOMRECV(3*JPNOTP)
!
#include "qabitu.h"
#include "fcobs.h"
!
      IBUFSEND = SIZE(ZCOMSEND)
      IBUFRECV = SIZE(ZCOMRECV)
      ISZFDP = JPNOTP
!
      ZNBOTL(:) = MNBOTL(:)
      ZNBOTP(:) = MNBOTP(:)
      ZPROTP(:) = 0.
!
      DO JO = 1 , NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA(ROBSAR(IADO+NCMOTP))
        ISTD = INTREA(ROBSAR(IADO+NCMSTD))
        IHALO = KBITLU(ISTD,9,1)
        IF (IHALO.NE.1) ZPROTP(IOTP) = ZPROTP(IOTP) + 1
      ENDDO

      IF (NPROC.GT.1) THEN
        ITAG = MTAGCOST
        ZCOMSEND(1:ISZFDP) = ZNBOTL(:)
        ZCOMSEND(ISZFDP+1:2*ISZFDP) = ZNBOTP(:)
        ZCOMSEND(2*ISZFDP+1:3*ISZFDP) = ZPROTP(:)
        DO JROC=1,NPROC-1+NCOSTLAG

          IF (JROC.LT.NPROC) THEN
            ISEND = MYSENDG(JROC)
            CALL MPE_SEND(ZCOMSEND,IBUFSEND,MREALT,NPRCIDS(ISEND),
     &       ITAG,0,0,0,IERR)
            IF(IERR.LT.0) CALL ABOR1(' CAPITO : ERROR IN MPE_SEND')
          ENDIF

          IF (JROC.GT.NCOSTLAG) THEN
            IRECV = MYRECVG(JROC)
            CALL MPE_RECV(ZCOMRECV,IBUFRECV,MREALT,NPRCIDS(IRECV),
     &       ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
            IF(IERR.LT.0) CALL ABOR1(' CAPITO : ERROR IN MPE_RECV')

            IF (ILREC.NE.3*JPNOTP) 
     &       CALL ABOR1
     &       ('CAPITO : RECEIVED MESSAGE HAS WRONG LENGTH')

            ZNBOTL(:) = ZNBOTL(:) + ZCOMRECV(1:ISZFDP)
            ZNBOTP(:) = ZNBOTP(:) + ZCOMRECV(ISZFDP+1:2*ISZFDP)
            ZPROTP(:) = ZPROTP(:) + ZCOMRECV(2*ISZFDP+1:3*ISZFDP)

          ENDIF
        ENDDO
      ENDIF

      CLADAT  = '       --  '

      CLAQUE(NSYNOP) = 'Categorie NSYNOP'
      CLAQUE(NAIREP) = 'Categorie NAIREP'
      CLAQUE(NSATOB) = 'Categorie NSATOB'
      CLAQUE(NDRIBU) = 'Categorie NDRIBU'
      CLAQUE(NTEMP ) = 'Categorie NTEMP '
      CLAQUE(NPILOT) = 'Categorie NPILOT'
      CLAQUE(NSATEM) = 'Categorie NSATEM'
      CLAQUE(NPAOB ) = 'Categorie NPAOB '
      CLAQUE(NSCATT) = 'Categorie NSCATT'
      CLAQUE(NRARAD) = 'Categorie NRARAD'

      CLONE(NSYNOP) = '----------------'
      CLONE(NAIREP) = '----------------'
      CLONE(NSATOB) = '----------------'
      CLONE(NDRIBU) = '----------------'
      CLONE(NTEMP ) = '--------------- '
      CLONE(NPILOT) = '----------------'
      CLONE(NSATEM) = '----------------'
      CLONE(NPAOB ) = '--------------- '
      CLONE(NSCATT) = '----------------'
      CLONE(NRARAD) = '----------------'

      INDJLO( 1)    = 17
      INDJLO( 2)    = 16
      INDJLO( 3)    = 15
      INDJLO( 4)    = 14
      INDJLO( 5)    = 13
      INDJLO( 6)    = 12
      INDJLO( 7)    = 11
      INDJLO( 8)    = 10
      INDJLO( 9)    =  9
      INDJLO(10)    =  8
      INDJLO(11)    =  7
      INDJLO(12)    =  6
      INDJLO(13)    =  5
      INDJLO(14)    =  4
      INDJLO(15)    =  3
      INDJLO(16)    =  2
      INDJLO(17)    =  1
      INDJLO(18)    = 36
      INDJLO(19)    = 35
      INDJLO(20)    = 34
      INDJLO(21)    = 33
      INDJLO(22)    = 32
      INDJLO(23)    = 31
      INDJLO(24)    = 30
      INDJLO(25)    = 29
      INDJLO(26)    = 28
      INDJLO(27)    = 27
      INDJLO(28)    = 26
      INDJLO(29)    = 25
      INDJLO(30)    = 24
      INDJLO(31)    = 23
      INDJLO(32)    = 22
      INDJLO(33)    = 21
      INDJLO(34)    = 20
      INDJLO(35)    = 19
      INDJLO(36)    = 18

      LLMPTO = .FALSE.

      IF (  ( LADSY1 .OR. LADSY2 .OR. LADSY3 .OR. LADSY4 )  .AND.
     &      ZNBOTP(NSYNOP).GT.0  )               LLMPTO(NSYNOP) = .TRUE.
      IF (  ( LADAI1 .OR. LADAI2 .OR. LADAI3 )  .AND.
     &      ZNBOTP(NAIREP).GT.0  )               LLMPTO(NAIREP) = .TRUE.
      IF (  ( LADSB1 .OR. LADSB2 .OR. LADSB3 .OR. LADSB4 .OR.
     &        LADSB5 )  .AND. 
     &      ZNBOTP(NSATOB).GT.0 ) LLMPTO(NSATOB) = .TRUE.
      IF (  ( LADDR1 .OR. LADDR2 .OR. LADDR3 .OR. LADDR4 )  .AND.
     &      ZNBOTP(NDRIBU).GT.0  )               LLMPTO(NDRIBU) = .TRUE.
      IF (  ( LADTP1 .OR. LADTP2 )  .AND.
     &      ZNBOTP(NTEMP).GT.0   )               LLMPTO(NTEMP)  = .TRUE.
      IF (  ( LADPL1 .OR. LADPL2 )  .AND. 
     &      ZNBOTP(NPILOT).GT.0  )               LLMPTO(NPILOT) = .TRUE.
      IF (  ( LADST1 .OR. LADST2 .OR. LADST3 )  .AND.
     &      ZNBOTP(NSATEM).GT.0  )               LLMPTO(NSATEM) = .TRUE.
      IF (  LADPB1 .AND. ZNBOTP(NPAOB).GT.0   )  LLMPTO(NPAOB)  = .TRUE.
      IF (  LADSC1 .AND. ZNBOTP(NSCATT).GT.0  )  LLMPTO(NSCATT) = .TRUE.
      IF (  LADRA1 .AND. ZNBOTP(NRARAD).GT.0  )  LLMPTO(NRARAD) = .TRUE.

!--------------------------------------------------------------------
!  - 1 -  IMPRESSIONS CONCERNANT LE CHARGEMENT DES OBS.
!         --------------------------------------------

      IAN    = NINDAT / 10000
      IMOIS  = MOD( NINDAT/100 , 100 )
      IJOUR  = MOD( NINDAT , 100 )
      IHEURE = NSSSSS / 3600
      IMINUT = ( NSSSSS - IHEURE*3600 ) / 60

      WRITE (CLADAT(2:9),'(I8)') MOBDD1(NCD1OD,1)
      WRITE (CLADAT(10:11),'(I2)') MOBDD1(NCD1OT,1)/10000
      IF ( CLADAT(10:10).EQ.' ' ) CLADAT(10:10) = '0'

      IF ( LDONAO ) THEN
        WRITE (KUNIT,1101) IJOUR,IMOIS,IAN,IHEURE,IMINUT
        WRITE (KUNIT,1103) CLADAT
        WRITE (KUNIT,1108)
        WRITE (KUNIT,1107) ZPROTP
        WRITE (KUNIT,1104) ZNBOTL
        WRITE (KUNIT,1105) ZNBOTP
      ELSE
        WRITE (KUNIT,1109)
      ENDIF

      WRITE (KUNIT,1110) NMXOTP,JPNOTP,NOBTOT,NOBSLN,
     &                   NLNDD1,NLNDD2,NLATM,NACTIM,JPXTIM
      WRITE (KUNIT,1111) NMXSOBT,JPXSOBT,NMXVAR,JPXVAR,NMXAREA,JPXAREA,
     &                   NMXOBS,NMXTOV,NMXNTV,NMXTIM
      WRITE (KUNIT,1112) NMXOBF,NMXWAG,NMXSET,NMXLEN,NOBSML,NOEXLN,
     &                   NOBTOV,NOBNTV
      WRITE (KUNIT,1113) NOBFNUM,JPNBTM,JPMXVAR
      WRITE (KUNIT,1114) JPNOMV,JPNOSV,JPNSMV,JPNSSV

!--------------------------------------------------------------------
!  - 2 -  IMPRESSION DES ECART-TYPES D'ERREUR D'OBSERVATION.
!         -------------------------------------------------

      WRITE (KUNIT,1200)

!  - 2.1 -  pour la categorie NSYNOP

      IF ( LLMPTO(NSYNOP) ) THEN
        WRITE (KUNIT,1211)
        WRITE (KUNIT,1201)
        WRITE (KUNIT,1212)ECTERO(NSYNOP,1,1,1)/RG,
     &   ECTERO(NSYNOP,1,2,1),ECTERO(NSYNOP,1,3,1),
     &   ECTERO(NSYNOP,1,4,1)
        WRITE (KUNIT,1213)ECTERO(NSYNOP,2,1,1)/RG,
     &   ECTERO(NSYNOP,2,2,1),ECTERO(NSYNOP,2,3,1),
     &   ECTERO(NSYNOP,2,4,1),ECTERO(NSYNOP,2,5,1)
      ENDIF

!  - 2.2 -  pour la categorie NAIREP

      IF ( LLMPTO(NAIREP) ) THEN
        WRITE (KUNIT,1221)
        WRITE (KUNIT,1222) (ECTERO(NAIREP,1,3,J1),J1=1,JPNVS)
        WRITE (KUNIT,1223) (ECTERO(NAIREP,1,2,J1),J1=1,JPNVS)
      ENDIF

!  - 2.3 -  pour la categorie NSATOB

      IF ( LLMPTO(NSATOB) ) THEN
        WRITE (KUNIT,1231)
        WRITE (KUNIT,1232) (ECTERO(NSATOB,1,3,J1),J1=1,JPNVS)
        WRITE (KUNIT,1233) (ECTERO(NSATOB,2,3,J1),J1=1,JPNVS)
        WRITE (KUNIT,1234) (ECTERO(NSATOB,3,3,J1),J1=1,JPNVS)
        WRITE (KUNIT,1235) (ECTERO(NSATOB,4,3,J1),J1=1,JPNVS)
        WRITE (KUNIT,1236) (ECTERO(NSATOB,5,3,J1),J1=1,JPNVS)
      ENDIF

!  - 2.4 -  pour la categorie NDRIBU

      IF ( LLMPTO(NDRIBU) ) THEN
        WRITE (KUNIT,1241)
        WRITE (KUNIT,1242)ECTERO(NDRIBU,1,1,1)/RG,ECTERO(NDRIBU,1,2,1),
     &   ECTERO(NDRIBU,1,3,1),   ECTERO(NDRIBU,1,5,1)
      ENDIF

!  - 2.5 -  pour la categorie NTEMP

      IF ( LLMPTO(NTEMP) ) THEN
        WRITE (KUNIT,1251)
        WRITE (KUNIT,1252) (ECTERO(NTEMP,1,1,J1)/RG,J1=1,JPNVS)
        WRITE (KUNIT,1253) (ECTERO(NTEMP,1,2,J1),J1=1,JPNVS)
        WRITE (KUNIT,1254) (ECTERO(NTEMP,1,3,J1),J1=1,JPNVS)
        WRITE (KUNIT,1255) (ECTERO(NTEMP,1,4,J1),J1=1,10)
      ENDIF

!  - 2.6 -  pour la categorie NPILOT

      IF ( LLMPTO(NPILOT) ) THEN
        WRITE (KUNIT,1261)
        WRITE (KUNIT,1262) (ECTERO(NPILOT,1,3,J1),J1=1,JPNVS)
      ENDIF

!  - 2.7 -  pour la categorie NSATEM

      IF ( LLMPTO(NSATEM) ) THEN
        WRITE(KUNIT,1271)
        WRITE(KUNIT,'(4X,19I4)') (NINT(REF_STAT(J,1)*.01),J=JPNVS,2,-1)
        J0 = JPNVS*(JPNVS-1)/2 + 1
        DO JB = JPNVS-1 , 1 , -1
          WRITE (KUNIT,'(I4,19(F4.0))') NINT(REF_STAT(JB,1)*.01),
     &     (ETEOST(J0-J1)/RG,J1=1,JPNVS-JB)
          J0 = J0 - JPNVS + JB
        ENDDO
        WRITE (KUNIT,1274) (ETEOHU(J1),J1=1,3)
      ENDIF

!  - 2.8 -  pour la categorie NPAOB

!  - 2.9 -  pour la categorie NSCATT

!  - 2.10 -  pour la categorie NRARAD

!--------------------------------------------------------------------
!  - 10 -  FORMATS.
!          -------

1101  FORMAT(/,6X,67('*'),/,6X,'*   LECTURE DU FICHIER D''OBSERVATI',
     &       'ONS DU ',I2,'/',I2,'/',I4,' A ',I2,'H',I2,' UTC   *',/,
     &       6X,67('*'),/)
1103  FORMAT(' Date fichier  : ',2X,A11)
1108  FORMAT(/,24X,'SY-SH',5X,'AIREP',5X,'SATOB',5X,'DRIBU',5X,' TEMP',
     &       5X,'PILOT',5X,'SATEM',5X,'PAOB ',5X,'SCAT.',5X,' RAD.',/)
1107  FORMAT(' Nombre d''obs. lues ',10(1X,I9))
1104  FORMAT(' Nombre d''obs lu+hal',10(1X,I9))
1105  FORMAT(' Nombre d''obs ch+hal',10(1X,I9))
1109  FORMAT(/,8X,64('*'),/,8X,'*   La lecture des observations n''es',
     &       't pas demandee   *',/,8X,64('*'),//)
1110  FORMAT(//,' Nombre maximum de types d''observations          ',
     &'                    NMXOTP   ',I10,'       JPNOTP   ',I10,/,
     &' Nombre effectif d''observations dans ROBSAR                ',
     &'          NOBTOT   ',I10,/,
     &' Longueur effective du tableau ROBSAR                       ',
     &'         NOBSLN   ',I10,/,
     &' Longueur du premier article d''info. generale              ',
     &'          NLNDD1   ',I10,/,
     &' Longueur du second article d''info. generale               ',
     &'          NLNDD2   ',I10,/,
     &' Nombre maximum de bandes de latitude (fich. obs.)          ',
     &'         NLATM    ',I10,/,
     &' Nombre de fourchettes temporelles                          ',
     &'         NACTIM   ',I10,'       JPXTIM   ',I10,/)
1111  FORMAT(' Nombre maximum de sous types d''observations        ',
     &'                 NMXSOBT  ',I10,'       JPXSOBT  ',I10,/,
     &' Nombre maximum de variables                                ',
     &'         NMXVAR   ',I10,'       JPXVAR   ',I10,/,
     &' Nombre maximum de zones                                    ',
     &'         NMXAREA  ',I10,'       JPXAREA  ',I10,/,
     &' Nombre maximum d''observations dans ROBSAR                 ',
     &'          NMXOBS   ',I10,/,
     &' Nombre maximum de TOVS dans ROBSAR                         ',
     &'         NMXTOV   ',I10,/,
     &' Nombre maximum d''observations non TOVS dans ROBSAR        ',
     &'          NMXNTV   ',I10,/,
     &' Nombre maximum de fourchettes temporelles                  ',
     &'         NMXTIM   ',I10)
1112  FORMAT(' Nombre maximum de fichiers d''observations          ',
     &'                 NMXOBF   ',I10,/,
     &' Nombre maximum de sections de parametres observes          ',
     &'         NMXWAG   ',I10,/,
     &' Nombre maximum de paquets d''observations                  ',
     &'          NMXSET   ',I10,/,
     &' Longueur maximale d''un paquet d''observations             ',
     &'           NMXLEN   ',I10,/,
     &' Longueur maximale possible du tableau ROBSAR               ',
     &'         NOBSML   ',I10,/,
     &' Longueur maximale possible du tableau ROLL                 ',
     &'         NOEXLN   ',I10,/,
     &' Nombre effectif de TOVS dans ROBSAR                        ',
     &'         NOBTOV   ',I10,/,
     &' Nombre effectif d''observations non TOVS dans ROBSAR       ',
     &'          NOBNTV   ',I10)
1113  FORMAT(' Nombre effectif de fichiers d''observations         ',
     &'                 NOBFNUM  ',I10,/,
     &' Nombre maximum de types de messages                        ',
     &'                                   JPNBTM   ',I10,/,
     &' Nombre de variables dans NVNUMB                            ',
     &'                                   JPMXVAR  ',I10)
1114  FORMAT(' Nombre de tableaux contenus dans le generique GOMMV ',
     &'                                          JPNOMV   ',I10,/,
     &' Nombre de tableaux contenus dans le generique GOSMV        ',
     &'                                   JPNOSV   ',I10,/,
     &' Nombre de tableaux contenus dans le generique GSMMV        ',
     &'                                   JPNSMV   ',I10,/,
     &' Nombre de tableaux contenus dans le generique GSSMV        ',
     &'                                   JPNSSV   ',I10,/)

1200  FORMAT(//,38X,53('*'),/,38X,'*   ECARTS-TYPES D''ERREURS D''OBS',
     &       'ERVATION UTILISES   *',/,38X,53('*'),//,'  Unites :   ',
     &       'niveaux pression        en hPa',/,'  ------     geopot',
     &       'entiel            en m',/,'             temperature   ',
     &       '          en degres',/,'             vent             ',
     &       '       en m/s',/,'             humidite relative      ',
     &       ' de 0 a 1',/,'             epaisseur de couche     en m',
     &       /,'             SST                     en degres')

1211  FORMAT(//'  Messages SYNOP, SHIP, etc...   (NSYNOP)',/,
     &         '  ----------------------------',/)
1201  FORMAT(30X,'Z        T        u/v      Hu       SST')
1212  FORMAT('       SYNOP           ',4F9.2)
1213  FORMAT('        SHIP           ',5F9.2)

1221  FORMAT(//,'  Messages AIREP   (NAIREP)',/,'  --------------',/)
1222  FORMAT(' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    ',
     &       '70    50    30    20    10',/,
     &       '      u/v        ',19F6.2)
1223  FORMAT('       T         ',19F6.2)

1231  FORMAT(//,'  Messages SATOB   (NSATOB)   u/v',/,'  ------------',
     &       '--',//,' pression en hPa  1000   950   900   850   ',
     &       '800   700   600   500   400   300   250   200   150   ',
     &       '100    70    50    30    20    10 ',/)
1232  FORMAT('     METEOSAT    ',19F6.2)
1233  FORMAT('       GOES      ',19F6.2)
1234  FORMAT('  sat. japonais  ',19F6.2)
1235  FORMAT('   sat. indien   ',19F6.2)
1236  FORMAT('   autres sat.   ',19F6.2)

1241  FORMAT(//,'  Messages DRIBU  (NDRIBU)',/,'  --------------')
1242  FORMAT(/,30X,'Z        T       u/v      SST',/,
     &       '       DRIBU           ',4F9.2)

1251  FORMAT(//,'  Messages TEMP   (NTEMP)',/,'  -------------',//,
     &       ' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    70',
     &       '    50    30    20    10',/)
1252  FORMAT('       Z         ',19F6.2)
1253  FORMAT('       T         ',19F6.2)
1254  FORMAT('      u/v        ',19F6.2)
1255  FORMAT(/,'   couches en hPa    sol   1000/950   950/900   900/',
     &       '850   850/800   800/700   700/600   600/500   500/400 ',
     &       '  400/300  aut. niv.',//,'       Hu     ',10F10.2,
     &       '     0.14 ')

1261  FORMAT(//,'  Messages PILOT   (NPILOT)',/,'  --------------',//,
     &       ' pression en hPa  1000   950   900   850   800   700',
     &       '   600   500   400   300   250   200   150   100    70 ',
     &       '   50    30    20    10',/)
1262  FORMAT('      u/v        ',19F6.2)

1271  FORMAT(//,'  Messages SATEM  (NSATEM)',/,'  -------------- ',/)
1274  FORMAT(/,'      humidite ',/,'      -------- ',//,
     &       ' 1000/700   700/500   500/300 ',/,3(F8.2,2X),/)

1300  FORMAT(///,37X,54('*'),/,37X,'*   NOMBRE D''OBSERVATIONS PAR BO',
     &       'ITES GEOGRAPHIQUES   *',/,37X,54('*'),///)
1301  FORMAT('      ',A16,/,'      ',A16,//,
     &       ' Calotte polaire nord : ',I4,/,' Calotte polaire sud  : ',
     &       I4,//,' Lon O a Lon E \ Lat  ',
     &       '  80    70    60    50    40    30    20    10     0   ',
     &       '-10   -20   -30   -40   -50   -60   -70   -80')
1302  FORMAT(3X,I3,' a ',I3,11X,16I6)

1303  FORMAT(//)

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAPITO
