      SUBROUTINE MAN_FCQ_BDM_FUS
!--------------------------------------------------------------------------
!  DK MAN_FCQ_BDM_FUS :  Fusion de deux fichiers pour la reecriture des
!                        codes qualite dans la BDM
!--------------------------------------------------------------------------

!  - 0 -  Declaration des variables
!         -------------------------
USE PARKIND1, ONLY : JPRD
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE FCQODB_MODULE

!      IMPLICIT  LOGICAL(L)
      IMPLICIT NONE

      INTEGER          , ALLOCATABLE :: IAMEND1    (:)
      INTEGER          , ALLOCATABLE :: IPRESS11   (:)
      INTEGER          , ALLOCATABLE :: IPRESS12   (:)
      INTEGER          , ALLOCATABLE :: IPRESS13   (:)
      INTEGER          , ALLOCATABLE :: ICQ_1      (:,:)
      INTEGER          , ALLOCATABLE :: ILELA_1    (:,:)
      INTEGER          , ALLOCATABLE :: IADR1      (:)
      INTEGER          , ALLOCATABLE :: ILECRI1    (:)
      INTEGER          , ALLOCATABLE :: IAMEND2    (:)
      INTEGER          , ALLOCATABLE :: IPRESS21   (:)
      INTEGER          , ALLOCATABLE :: IPRESS22   (:)
      INTEGER          , ALLOCATABLE :: IPRESS23   (:)
      INTEGER          , ALLOCATABLE :: ICQ_2      (:,:)
      INTEGER          , ALLOCATABLE :: ILELA_2    (:,:)
      INTEGER          , ALLOCATABLE :: IADR2      (:)
      REAL             , ALLOCATABLE :: ZLAT1      (:)
      REAL             , ALLOCATABLE :: ZLON1      (:)
      REAL             , ALLOCATABLE :: ZLAT2      (:)
      REAL             , ALLOCATABLE :: ZLON2      (:)
      CHARACTER(LEN=14), ALLOCATABLE :: CLDAT1     (:)
      CHARACTER(LEN=10), ALLOCATABLE :: CLSID1     (:)
      CHARACTER(LEN=14), ALLOCATABLE :: CLDAT2     (:)
      CHARACTER(LEN=10), ALLOCATABLE :: CLSID2     (:)
      INTEGER          , ALLOCATABLE :: IWORK      (:)
      INTEGER          , ALLOCATABLE :: IINDEX      (:)
      INTEGER (KIND=8) , ALLOCATABLE :: ISUITE     (:)
      INTEGER , ALLOCATABLE      :: I_ECR_CPL  (:)
      INTEGER , ALLOCATABLE      :: I_ECR_PRO  (:)
      CHARACTER(LEN=30) :: chaine

      INTEGER (KIND=8) :: INBATOT,INBAPRO

      LOGICAL   :: LLFIC2,LLPRINT

      CHARACTER(LEN=5)  :: CLFLAG1, CLFLAG2
      CHARACTER(LEN=12) :: CLSID, CLLAT, CLLON
      CHARACTER(LEN=14) :: CLDATE1, CLDATE2
      CHARACTER(LEN=15) :: CLSIDB
      CHARACTER(LEN=16) :: CLDAT
      CHARACTER(LEN=19) :: CLDATB
      CHARACTER(LEN=20) :: CLMESB1, CLMESB2, CLM1, CLM2
      CHARACTER(LEN=55) :: CLIGNE

      CHARACTER(LEN=20), ALLOCATABLE :: CLTM(:), CLTYM(:)

      INTEGER   INBART1,INBART2,ILAT2,IND_1_2, INBVAL
      INTEGER :: IAMEND,IGOR,IMODE,INALU,INBALU,IND,INTM,IRENE,IVAN
      INTEGER :: I,J,J1,J2,JI1,JI2,JJ
      REAL :: ZLATF,ZLONF

      INTEGER, ALLOCATABLE :: ICQ(:), ILELA(:), ITEST(:), ICQ_N(:), ILELA_N(:)
      INTEGER, ALLOCATABLE :: IDLAT1(:), IFLAT1(:), INBO(:,:)
      REAL, ALLOCATABLE    :: ZDLAT(:), ZFLAT(:)
      
      REAL(KIND=JPRD) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK('MAN_FCQ_BDM_FUS',0,ZHOOK_HANDLE)

      ALLOCATE(CLTM(30),CLTYM(30))
      ALLOCATE(ICQ(30),ILELA(30),ITEST(30),ICQ_N(30),ILELA_N(30))
      ALLOCATE(IDLAT1(36),IFLAT1(36),INBO(30,3))
      ALLOCATE(ZDLAT(36),ZFLAT(36))

      LLFIC2  = .TRUE.
      LLPRINT = .FALSE.
      INBATOT = 0
      INBAPRO = 0
      INBO    = 0
      CLTM    = '                    '

      CLTYM     = '                    '
      CLTYM( 1) = 'SYNOP               '
      CLTYM( 2) = 'SYNOP               '
      CLTYM( 3) = 'SYNOR               '
      CLTYM( 4) = 'RADOMEH             '
      CLTYM( 5) = 'SHIP                '
      CLTYM( 6) = 'SHIP                '
      CLTYM( 7) = 'AIREP               '
      CLTYM( 8) = 'AMDAR               '
      CLTYM( 9) = 'ACAR                '
      CLTYM(10) = 'SATOB               '
      CLTYM(11) = 'SATGEO              '
      CLTYM(12) = 'BUOY                '
      CLTYM(13) = 'BATHY               '
      CLTYM(14) = 'TESAC               '
      CLTYM(15) = 'TEMP                '
      CLTYM(16) = 'TEMPSHIP            '
      CLTYM(17) = 'TEMPDROP            '
      CLTYM(18) = 'TEMPMOBIL           '
      CLTYM(19) = 'PILOT               '
      CLTYM(20) = 'PILOTSHIP           '
      CLTYM(21) = 'PROFILER            '
      CLTYM(22) = 'EUROPROFIL          '
      CLTYM(23) = 'PILOTMOBIL          '
      CLTYM(24) = 'SATEM               '
      CLTYM(25) = 'TOVS120             '
      CLTYM(26) = 'ATOVS               '
      CLTYM(27) = 'ERS1UWI             '

      ITEST     = 1
      ITEST( 9) = 3
      ITEST(10) = 3
      ITEST(14) = 2
      ITEST(15) = 2
      ITEST(16) = 2
      ITEST(17) = 2
      ITEST(18) = 2
      ITEST(19) = 2
      ITEST(20) = 2
      ITEST(21) = 2
      ITEST(22) = 2
      ITEST(23) = 4
      ITEST(24) = 2
      ITEST(25) = 2
      ITEST(26) = 2

      DO J=1,36
        ZDLAT(J) = -90 + (J-1)*5
        ZFLAT(J) = ZDLAT(J) + 4.99999
      ENDDO
      ZFLAT(36) = 90.
      WRITE (NULOUT,501)

!--------------------------------------------------------------------------

!  - 1 -  Ouverture des fichiers a fusionner
!         ----------------------------------

      OPEN (1,FILE='FCQ_BDM_CPL',STATUS='OLD',FORM='FORMATTED', &
     &      IOSTAT=IGOR)
      OPEN (2,FILE='FCQ_BDM_RED',STATUS='OLD',FORM='FORMATTED', &
     &      IOSTAT=IVAN)
      OPEN (3,FILE='FCQ_BDM_RED_P',STATUS='NEW',FORM='FORMATTED', &
     &      IOSTAT=IRENE)

      IF ( IGOR /= 0 ) THEN
        WRITE (NULOUT,101) IGOR
        STOP
      ENDIF

      IF ( IVAN /= 0 ) THEN
        WRITE (NULOUT,102) IVAN
        STOP
      ENDIF

      IF ( IRENE /= 0 ) THEN
        WRITE (NULOUT,103) IRENE
        STOP
      ENDIF

 101  FORMAT(//,' Probleme lors de l''ouverture du fichier FCQ_BDM_CPL', &
     &       /,5X,'code reponse : ',I15,//)
 102  FORMAT(//,' Probleme lors de l''ouverture du fichier FCQ_BDM_RED', &
     &       /,5X,'code reponse : ',I15,//)
 103  FORMAT(//,' Probleme lors de l''ouverture du fichier ', &
     &       'FCQ_BDM_RED_P',/,5X,'code reponse : ',I15,//)

!--------------------------------------------------------------------------

!  - 2 -  Recherche des articles non dupliques
!         ------------------------------------

  READ (1,*,END=205) chaine
  READ (2,*,END=204) chaine
 200  READ (1,*,END=205) CLFLAG1,CLMESB1,CLDATE1,INBART1,INBVAL

      ALLOCATE ( ZLAT1(INBART1)            )
      ALLOCATE ( ZLON1(INBART1)            )
      ALLOCATE ( CLDAT1(INBART1)           )
      ALLOCATE ( CLSID1(INBART1)           )
      ALLOCATE ( IAMEND1(INBART1)          )
      ALLOCATE ( IPRESS11(INBART1)         )
      ALLOCATE ( IPRESS12(INBART1)         )
      ALLOCATE ( IPRESS13(INBART1)         )
      ALLOCATE ( ILECRI1(INBART1)          )
      ALLOCATE ( IADR1(INBART1)            )
      ALLOCATE ( ICQ_1(INBART1,30)    )
      ALLOCATE ( ILELA_1(INBART1,30)  )

      IF ( LLPRINT ) THEN
        WRITE (NULOUT,201)
        WRITE (NULOUT,202) 'ZLAT1     ',SIZE(ZLAT1   ),SHAPE(ZLAT1   )
        WRITE (NULOUT,202) 'ZLON1     ',SIZE(ZLON1   ),SHAPE(ZLON1   )
        WRITE (NULOUT,202) 'CLDAT1    ',SIZE(CLDAT1  ),SHAPE(CLDAT1  )
        WRITE (NULOUT,202) 'CLSID1    ',SIZE(CLSID1  ),SHAPE(CLSID1  )
        WRITE (NULOUT,202) 'IAMEND1   ',SIZE(IAMEND1 ),SHAPE(IAMEND1 )
        WRITE (NULOUT,202) 'IPRESS11  ',SIZE(IPRESS11),SHAPE(IPRESS11)
        WRITE (NULOUT,202) 'IPRESS12  ',SIZE(IPRESS12),SHAPE(IPRESS12)
        WRITE (NULOUT,202) 'IPRESS13  ',SIZE(IPRESS13),SHAPE(IPRESS13)
        WRITE (NULOUT,202) 'ILECRI1   ',SIZE(ILECRI1 ),SHAPE(ILECRI1 )
        WRITE (NULOUT,202) 'IADR1     ',SIZE(IADR1   ),SHAPE(IADR1   )
        WRITE (NULOUT,202) 'ICQ_1     ',SIZE(ICQ_1   ),SHAPE(ICQ_1   )
        WRITE (NULOUT,202) 'ILELA_1   ',SIZE(ILELA_1 ),SHAPE(ILELA_1 )
      ENDIF

      IADR1   = 0
      ILECRI1 = 0

      DO J=1,INBART1
        READ (1,*) ZLAT1(J),ZLON1(J),CLDAT1(J),CLSID1(J), &
     &             IAMEND1(J),ICQ_N(1:INBVAL),ILELA_N(1:INBVAL)
        IPRESS11(J) = ICQ_N(1)
        IPRESS12(J) = ICQ_N(2)
        IPRESS13(J) = ICQ_N(3)
        ICQ_1(J,1:INBVAL) = ICQ_N(1:INBVAL)
        ILELA_1(J,1:INBVAL) = ILELA_N(1:INBVAL)
      ENDDO

      IF ( LLFIC2 ) THEN
        READ (2,*,END=204) CLFLAG2,CLMESB2,CLDATE2,INBART2,INBVAL
        WRITE (3,401) CLFLAG2,CLMESB2,CLDATE2,INBART2,INBVAL
      ENDIF
      IF ( CLMESB1 /= CLMESB2 ) THEN
        LLFIC2 = .FALSE.
      ELSE
        LLFIC2 = .TRUE.
      ENDIF

      IF ( .NOT.LLFIC2 ) GOTO 204

      ALLOCATE ( ZLAT2(INBART2)            )
      ALLOCATE ( ZLON2(INBART2)            )
      ALLOCATE ( CLDAT2(INBART2)           )
      ALLOCATE ( CLSID2(INBART2)           )
      ALLOCATE ( IAMEND2(INBART2)          )
      ALLOCATE ( IPRESS21(INBART2)         )
      ALLOCATE ( IPRESS22(INBART2)         )
      ALLOCATE ( IPRESS23(INBART2)         )
      ALLOCATE ( IADR2(INBART2)            )
      ALLOCATE ( ICQ_2(INBART2,30)    )
      ALLOCATE ( ILELA_2(INBART2,30)  )

      ALLOCATE ( IWORK(INBART1)            )
      ALLOCATE ( IINDEX(INBART1)            )
      ALLOCATE ( ISUITE(INBART1)           )

      IF ( LLPRINT ) THEN
        WRITE (NULOUT,202) 'ZLAT2     ',SIZE(ZLAT2   ),SHAPE(ZLAT2   )
        WRITE (NULOUT,202) 'ZLON2     ',SIZE(ZLON2   ),SHAPE(ZLON2   )
        WRITE (NULOUT,202) 'CLDAT2    ',SIZE(CLDAT2  ),SHAPE(CLDAT2  )
        WRITE (NULOUT,202) 'CLSID2    ',SIZE(CLSID2  ),SHAPE(CLSID2  )
        WRITE (NULOUT,202) 'IAMEND2   ',SIZE(IAMEND2 ),SHAPE(IAMEND2 )
        WRITE (NULOUT,202) 'IPRESS21  ',SIZE(IPRESS21),SHAPE(IPRESS21)
        WRITE (NULOUT,202) 'IPRESS22  ',SIZE(IPRESS22),SHAPE(IPRESS22)
        WRITE (NULOUT,202) 'IPRESS23  ',SIZE(IPRESS23),SHAPE(IPRESS23)
        WRITE (NULOUT,202) 'IADR2     ',SIZE(IADR2   ),SHAPE(IADR2   )
        WRITE (NULOUT,202) 'ICQ_2     ',SIZE(ICQ_2   ),SHAPE(ICQ_2   )
        WRITE (NULOUT,202) 'ILELA_2   ',SIZE(ILELA_2 ),SHAPE(ILELA_2 )
        WRITE (NULOUT,202) 'IWORK     ',SIZE(IWORK   ),SHAPE(IWORK   )
        WRITE (NULOUT,202) 'IINDEX     ',SIZE(IINDEX   ),SHAPE(IINDEX   )
        WRITE (NULOUT,202) 'ISUITE    ',SIZE(ISUITE  ),SHAPE(ISUITE  )
        WRITE (NULOUT,203)
      ENDIF

 201  FORMAT(/,'   Allocation de tableaux ',/,3X,22('-'),/)
 202  FORMAT(' tableau ',A10,' alloue ',8I8)
 203  FORMAT(/)

      IDLAT1  = 0
      IFLAT1  = 0
      IADR2   = 0

      DO J=1,INBART2
        READ (2,*) ZLAT2(J),ZLON2(J),CLDAT2(J),CLSID2(J), &
     &             IAMEND2(J),ICQ_N(1:INBVAL),ILELA_N(1:INBVAL)
        IPRESS21(J) = ICQ_N(1)
        IPRESS22(J) = ICQ_N(2)
        IPRESS23(J) = ICQ_N(3)
        ICQ_2(J,1:INBVAL) = ICQ_N(1:INBVAL)
        ILELA_2(J,1:INBVAL) = ILELA_N(1:INBVAL)
      ENDDO

!  tri par latitudes croissantes
!  -----------------------------

      DO J=1,INBART1
        ISUITE(J) = J + NINT((ZLAT1(J)+90.)*10.)*1000000
      ENDDO
      IMODE = 0
      CALL MAN_ORDERS(IMODE,IWORK,ISUITE,IINDEX,INBART1)
      DO J=1,INBART1
        IMODE=ISUITE(IINDEX(J))
        IADR1(J) = MOD( IMODE , 1000000 )
      ENDDO
      DO J=1,INBART1
        JJ = IADR1(J)
        I = MIN( INT(ZLAT1(JJ)+90.)/5 + 1, 36 )
        IF ( IDLAT1(I) == 0 ) IDLAT1(I) = J
        IFLAT1(I) = J
      ENDDO

      DO J=1,INBART2
        ISUITE(J) = J + NINT((ZLAT2(J)+90.)*10.)*1000000
      ENDDO
      IMODE = 0
      CALL MAN_ORDERS(IMODE,IWORK,ISUITE,IINDEX,INBART2)
      DO J=1,INBART2
        IMODE=ISUITE(IINDEX(J))
        IADR2(J) = MOD( IMODE , 1000000 )
      ENDDO

!  initialisation du tableau ILECRI1
!  ---------------------------------

!    = 1  le message est dans les deux fichiers
!    = 0  le message n'est que dans le fichier FCQ_BDM_CPL

      IND = 0
      DO J=1,30
        IF ( trim(CLMESB2) == trim(CLTYM(J)) ) IND = J
      ENDDO
      IF ( IND == 0 ) THEN
        WRITE (NULOUT,206) CLMESB2,CLTYM
        STOP
      ENDIF
      DO JI2=1,INBART2
        J2      = IADR2(JI2)
        ILAT2   = MIN( INT(ZLAT2(J2)+90.)/5 + 1, 36 )
        IND_1_2 = 0
!cdir NOVECTOR
        DO JI1=IDLAT1(ILAT2),IFLAT1(ILAT2)
          J1 = IADR1(JI1)
          IF ( ITEST(IND) == 1 ) THEN
            IF ( ZLAT1(J1) == ZLAT2(J2)       .AND.  &
     &           ZLON1(J1) == ZLON2(J2)       .AND. &
     &           CLDAT1(J1) == CLDAT2(J2)     .AND. &
     &           CLSID1(J1) == CLSID2(J2)     .AND. &
     &           IAMEND1(J1) == IAMEND2(J2)         ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ELSE IF ( ITEST(IND) == 2 ) THEN
            IF ( ZLAT1(J1) == ZLAT2(J2)       .AND.  &
     &           ZLON1(J1) == ZLON2(J2)       .AND. &
     &           CLDAT1(J1) == CLDAT2(J2)     .AND. &
     &           CLSID1(J1) == CLSID2(J2)     .AND. &
     &           IAMEND1(J1) == IAMEND2(J2)   .AND. &
     &           IPRESS11(J1) == IPRESS21(J2)       ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ELSE IF ( ITEST(IND) == 3 ) THEN
            IF ( ZLAT1(J1) == ZLAT2(J2)       .AND.  &
     &           ZLON1(J1) == ZLON2(J2)       .AND. &
     &           CLDAT1(J1) == CLDAT2(J2)     .AND. &
     &           CLSID1(J1) == CLSID2(J2)     .AND. &
     &           IAMEND1(J1) == IAMEND2(J2)   .AND. &
     &           IPRESS11(J1) == IPRESS21(J2) .AND. &
     &           IPRESS12(J1) == IPRESS22(J2)       ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ELSE IF ( ITEST(IND) == 4 ) THEN
            IF ( ZLAT1(J1) == ZLAT2(J2)       .AND.  &
     &           ZLON1(J1) == ZLON2(J2)       .AND. &
     &           CLDAT1(J1) == CLDAT2(J2)     .AND. &
     &           CLSID1(J1) == CLSID2(J2)     .AND. &
     &           IAMEND1(J1) == IAMEND2(J2)   .AND. &
     &           IPRESS11(J1) == IPRESS21(J2) .AND. &
     &           IPRESS12(J1) == IPRESS22(J2) .AND. &
     &           IPRESS13(J1) == IPRESS23(J2)       ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ENDIF
        ENDDO
        ICQ_N   = 99
        ILELA_N = -1
        IF ( IND_1_2 /= 0 ) THEN
          DO JJ=1,INBVAL
            IF ( ICQ_2(J2,JJ) /= 99 ) THEN
              ICQ_N(JJ) = ICQ_2(J2,JJ)
            ELSE
              ICQ_N(JJ) = ICQ_1(IND_1_2,JJ)
            ENDIF
            IF ( ILELA_2(J2,JJ) /= -1 ) THEN
              ILELA_N(JJ) = ILELA_2(J2,JJ)
            ELSE
              ILELA_N(JJ) = ILELA_1(IND_1_2,JJ)
            ENDIF
          ENDDO
        ELSE
          ICQ_N(1:INBVAL) = ICQ_2(J2,1:INBVAL)
          ILELA_N(1:INBVAL) = ILELA_2(J2,1:INBVAL)
        ENDIF
        CLDATB       = " '                '"
        CLSIDB       = " '            '"
        CLLAT        = " 9999.99999 "
        CLLON        = " 9999.99999 "
        CLDATB(3:18) = CLDAT2(J2)
        CLSIDB(3:14) = CLSID2(J2)
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT2(J2)
        WRITE (CLLON(2:11),'(F10.5)') ZLON2(J2)
        WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND2(J2),ICQ_N(1:INBVAL),ILELA_N(1:INBVAL)
      ENDDO

      DEALLOCATE ( ZLAT2    )
      DEALLOCATE ( ZLON2    )
      DEALLOCATE ( CLDAT2   )
      DEALLOCATE ( CLSID2   )
      DEALLOCATE ( IAMEND2  )
      DEALLOCATE ( IPRESS21 )
      DEALLOCATE ( IPRESS22 )
      DEALLOCATE ( IPRESS23 )
      DEALLOCATE ( IADR2    )
      DEALLOCATE ( ICQ_2    )
      DEALLOCATE ( ILELA_2  )

      DEALLOCATE ( IWORK    )
      DEALLOCATE ( IINDEX    )
      DEALLOCATE ( ISUITE   )

!  initialisation du tableau I_ECR_CPL
!  -----------------------------------

 204  INBAPRO = INBAPRO + INBART1

      ALLOCATE ( I_ECR_PRO(INBAPRO)  )

      IF ( ALLOCATED( I_ECR_CPL ) ) THEN
        I_ECR_PRO(1:INBATOT) = I_ECR_CPL(1:INBATOT)
        DEALLOCATE( I_ECR_CPL )
      ENDIF

      DO J=1,INBART1
        I_ECR_PRO(INBATOT+J) = ILECRI1(J)
      ENDDO

      INBATOT = INBATOT + INBART1
      ALLOCATE ( I_ECR_CPL(INBATOT)  )
      I_ECR_CPL(1:INBAPRO) = I_ECR_PRO(1:INBAPRO)
      DEALLOCATE( I_ECR_PRO )

      DEALLOCATE ( ZLAT1    )
      DEALLOCATE ( ZLON1    )
      DEALLOCATE ( CLDAT1   )
      DEALLOCATE ( CLSID1   )
      DEALLOCATE ( IAMEND1  )
      DEALLOCATE ( IPRESS11 )
      DEALLOCATE ( IPRESS12 )
      DEALLOCATE ( IPRESS13 )
      DEALLOCATE ( ILECRI1  )
      DEALLOCATE ( IADR1    )
      DEALLOCATE ( ICQ_1    )
      DEALLOCATE ( ILELA_1  )

      GOTO 200

 205  CLOSE(1)
      CLOSE(2)
      CLOSE(3)

 206  FORMAT(//,' Probleme lors de la recherche du type de message ',//, &
     &       6X,'CLMESB2  = ',A20,//,6X,'CLTYM(.) = ',A20,/, &
     &       29(17X,A20,/),/)

!--------------------------------------------------------------------------

!  - 3 -  Nouvelle ouverture des fichiers a fusionner et 
!         ouverture du fichier resultat de la fusion
!         ----------------------------------------------

      OPEN (1,FILE='FCQ_BDM_CPL',STATUS='OLD',FORM='FORMATTED', &
     &      IOSTAT=IGOR)
      OPEN (2,FILE='FCQ_BDM_RED_P',STATUS='OLD',FORM='FORMATTED', &
     &      IOSTAT=IVAN)
      OPEN (3,FILE='FCQ_BDM_FUS',STATUS='NEW',FORM='FORMATTED', &
     &      IOSTAT=IRENE)

      IF ( IGOR /= 0 ) THEN
        WRITE (NULOUT,301)
        STOP
      ENDIF

      IF ( IVAN /= 0 ) THEN
        WRITE (NULOUT,302)
        STOP
      ENDIF

      IF ( IRENE /= 0 ) THEN
        WRITE (NULOUT,303)
        STOP
      ENDIF

 301  FORMAT(//,' Probleme lors de la seconde ouverture du fichier ', &
     &       'FCQ_BDM_CPL',/,5X,'code reponse : ',I15,//)
 302  FORMAT(//,' Probleme lors de la seconde ouverture du fichier ', &
     &       'FCQ_BDM_RED',/,5X,'code reponse : ',I15,//)
 303  FORMAT(//,' Probleme lors de l''ouverture du fichier FCQ_BDM_FUS', &
     &       /,5X,'code reponse : ',I15,//)

!--------------------------------------------------------------------------

!  - 4 -  Creation du fichier final
!         -------------------------

      INALU  = 0
      LLFIC2 = .TRUE.
      INTM   = 0
      CLDATB = " '                '"
      CLSIDB = " '            '"

      READ (1,'(a30)',END=402) chaine ;  WRITE (3,'(a30)') chaine
 400  READ (1,*,END=402) CLFLAG1,CLMESB1,CLDATE1,INBART1,INBVAL
      WRITE (3,401) CLFLAG1,CLMESB1,CLDATE1,INBART1,INBVAL
 401  FORMAT('  ''',A5,''' ''',A20,''' ''',A14,'''  ',I10,i8)
      INTM         = INTM + 1
      CLTM(INTM)   = CLMESB1
      INBO(INTM,1) = INBART1
      DO J=1,INBART1
        READ (1,*) ZLATF,ZLONF,CLDAT,CLSID,IAMEND,ICQ(1:INBVAL),ILELA(1:INBVAL)
        INBALU = INBALU + 1
        IF ( I_ECR_CPL(INBALU) == 0 ) THEN
          CLDATB(3:18) = CLDAT
          CLSIDB(3:14) = CLSID
          CLLAT        = " 9999.99999 "
          CLLON        = " 9999.99999 "
          WRITE (CLLAT(2:11),'(F10.5)') ZLATF
          WRITE (CLLON(2:11),'(F10.5)') ZLONF
          WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND,ICQ(1:INBVAL),&
                    & ILELA(1:INBVAL)
          INBO(INTM,3) = INBO(INTM,3) + 1
        ENDIF
      ENDDO

      IF ( LLFIC2 ) then
        READ (2,*,END=400) CLFLAG2,CLMESB2,CLDATE2,INBART2,INBVAL
      endif
      IF ( CLMESB1 /= CLMESB2 ) THEN
        LLFIC2 = .FALSE.
      ELSE
        LLFIC2 = .TRUE.
      ENDIF
      IF ( LLFIC2 ) THEN
        INBO(INTM,2) = INBART2
        DO J=1,INBART2
          READ (2,*) ZLATF,ZLONF,CLDAT,CLSID,IAMEND,ICQ(1:INBVAL),&
                   & ILELA(1:INBVAL)
          CLDATB(3:18) = CLDAT
          CLSIDB(3:14) = CLSID
          CLLAT        = " 9999.99999 "
          CLLON        = " 9999.99999 "
          WRITE (CLLAT(2:11),'(F10.5)') ZLATF
          WRITE (CLLON(2:11),'(F10.5)') ZLONF
          WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND,ICQ(1:INBVAL),&
                    & ILELA(1:INBVAL)
          INBO(INTM,3) = INBO(INTM,3) + 1
        ENDDO
      ENDIF

      IF ( INBO(INTM,1) > INBO(INTM,3) ) THEN
        DO JJ=INBO(INTM,3)+1,INBO(INTM,1)
          WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND,ICQ(1:INBVAL),&
                    & ILELA(1:INBVAL)
        ENDDO
      ENDIF

      GOTO 400

 402  CLOSE(1)
      CLOSE(2)
      CLOSE(3)

!--------------------------------------------------------------------------

      WRITE (NULOUT,502)
      DO J=1,INBVAL
        IF ( INBO(J,1) /= 0 ) THEN
          WRITE (NULOUT,503) CLTM(J),INBO(J,1),INBO(J,2),INBO(J,3)
        ENDIF
      ENDDO
      WRITE (NULOUT,504)

      DEALLOCATE(CLTM)
      DEALLOCATE(CLTYM)
      DEALLOCATE(ICQ)
      DEALLOCATE(ILELA)
      DEALLOCATE(ITEST)
      DEALLOCATE(ICQ_N)
      DEALLOCATE(ILELA_N)
      DEALLOCATE(IDLAT1)
      DEALLOCATE(IFLAT1)
      DEALLOCATE(INBO)
      DEALLOCATE(ZDLAT)
      DEALLOCATE(ZFLAT)

      IF (LHOOK) CALL DR_HOOK('MAN_FCQ_BDM_FUS',1,ZHOOK_HANDLE)

 501  FORMAT(/,7X,32('*'),/,6X,'*    Debut de MAN_FCQ_BDM_FUS    *',/, &
     &       7X,32('*'),//)
 502  FORMAT(24X,'cmafoc_cpl     cmafoc_red     cmafoc_fus',/)
 503  FORMAT(2X,A20,3(I10,5X))
 504  FORMAT(//,7X,30('*'),/,6X,'*    Fin de MAN_FCQ_BDM_FUS    *',/, &
     &       7X,30('*'),//)

      RETURN
      END SUBROUTINE MAN_FCQ_BDM_FUS
