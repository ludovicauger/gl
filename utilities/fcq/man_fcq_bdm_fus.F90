      SUBROUTINE MAN_FCQ_BDM_FUS
!--------------------------------------------------------------------------
!  DK MAN_FCQ_BDM_FUS :  Fusion de deux fichiers pour la reecriture des
!                        codes qualite dans la BDM
!--------------------------------------------------------------------------

!  - 0 -  Declaration des variables
!         -------------------------
USE PARKIND1, ONLY : JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE FCQODB_MODULE

      IMPLICIT  LOGICAL(L)

      INTEGER          , POINTER :: IAMEND1    (:)
      INTEGER          , POINTER :: IPRESS11   (:)
      INTEGER          , POINTER :: IPRESS12   (:)
      INTEGER          , POINTER :: IPRESS13   (:)
      INTEGER          , POINTER :: ICQ_1      (:,:)
      INTEGER          , POINTER :: ILELA_1    (:,:)
      INTEGER          , POINTER :: IADR1      (:)
      INTEGER          , POINTER :: ILECRI1    (:)
      INTEGER          , POINTER :: IAMEND2    (:)
      INTEGER          , POINTER :: IPRESS21   (:)
      INTEGER          , POINTER :: IPRESS22   (:)
      INTEGER          , POINTER :: IPRESS23   (:)
      INTEGER          , POINTER :: ICQ_2      (:,:)
      INTEGER          , POINTER :: ILELA_2    (:,:)
      INTEGER          , POINTER :: IADR2      (:)
      REAL             , POINTER :: ZLAT1      (:)
      REAL             , POINTER :: ZLON1      (:)
      REAL             , POINTER :: ZLAT2      (:)
      REAL             , POINTER :: ZLON2      (:)
      CHARACTER (14)   , POINTER :: CLDAT1     (:)
      CHARACTER (10)   , POINTER :: CLSID1     (:)
      CHARACTER (14)   , POINTER :: CLDAT2     (:)
      CHARACTER (10)   , POINTER :: CLSID2     (:)
      INTEGER          , POINTER :: IWORK      (:)
      INTEGER          , POINTER :: INDEX      (:)
      INTEGER (KIND=8) , POINTER :: ISUITE     (:)
      INTEGER , ALLOCATABLE      :: I_ECR_CPL  (:)
      INTEGER , ALLOCATABLE      :: I_ECR_PRO  (:)
      CHARACTER (30) :: chaine

      INTEGER (KIND=8)           :: INBATOT,INBAPRO

      LOGICAL   LLFIC2,LLPRINT
      CHARACTER CLFLAG1*5,CLFLAG2*5,CLMESB1*20,CLMESB2*20
      CHARACTER CLM1*20,CLM2*20,CLTM(30)*20,CLTYM(30)*20
      CHARACTER CLDATE1*14,CLDATE2*14,CLIGNE*55
      CHARACTER CLDAT*16,CLSID*12,CLDATB*19,CLSIDB*15
      CHARACTER CLLAT*12,CLLON*12

      INTEGER   INBART1,INBART2,ILAT2,IND_1_2
      INTEGER   ICQ(30),ILELA(30),ITEST(30)
      INTEGER   ICQ_N(30),ILELA_N(30)
      INTEGER   IDLAT1(36),IFLAT1(36)
      INTEGER   INBO(30,3)
      REAL      ZDLAT(36),ZFLAT(36)
      REAL(KIND=JPRB) :: ZHOOK_HANDLE

      integer inbval
      IF (LHOOK) CALL DR_HOOK('MAN_FCQ_BDM_FUS',0,ZHOOK_HANDLE)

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

      IF ( IGOR.NE.0 ) THEN
        WRITE (NULOUT,101) IGOR
        STOP
      ENDIF

      IF ( IVAN.NE.0 ) THEN
        WRITE (NULOUT,102) IVAN
        STOP
      ENDIF

      IF ( IRENE.NE.0 ) THEN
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
 200  READ (1,*,END=205) CLFLAG1,CLMESB1,CLDATE1,INBART1,inbval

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
     &             IAMEND1(J),ICQ_N(1:inbval),ILELA_N(1:inbval)
        IPRESS11(J) = ICQ_N(1)
        IPRESS12(J) = ICQ_N(2)
        IPRESS13(J) = ICQ_N(3)
        DO JJ=1,inbval
          ICQ_1(J,JJ)   = ICQ_N(JJ)
          ILELA_1(J,JJ) = ILELA_N(JJ)
        ENDDO
      ENDDO

      IF ( LLFIC2 ) THEN
        READ (2,*,END=204) CLFLAG2,CLMESB2,CLDATE2,INBART2,inbval
        WRITE (3,401) CLFLAG2,CLMESB2,CLDATE2,INBART2,inbval
      ENDIF
      IF ( CLMESB1.NE.CLMESB2 ) THEN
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
      ALLOCATE ( INDEX(INBART1)            )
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
        WRITE (NULOUT,202) 'INDEX     ',SIZE(INDEX   ),SHAPE(INDEX   )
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
     &             IAMEND2(J),ICQ_N(1:inbval),ILELA_N(1:inbval)
        IPRESS21(J) = ICQ_N(1)
        IPRESS22(J) = ICQ_N(2)
        IPRESS23(J) = ICQ_N(3)
        DO JJ=1,inbval
          ICQ_2(J,JJ)   = ICQ_N(JJ)
          ILELA_2(J,JJ) = ILELA_N(JJ)
        ENDDO
      ENDDO

!  tri par latitudes croissantes
!  -----------------------------

      DO J=1,INBART1
        ISUITE(J) = J + NINT((ZLAT1(J)+90.)*10.)*1000000
      ENDDO
      IMODE = 0
      CALL MAN_ORDERS(IMODE,IWORK,ISUITE,INDEX,INBART1)
      DO J=1,INBART1
        IMODE=ISUITE(INDEX(J))
        IADR1(J) = MOD( IMODE , 1000000 )
      ENDDO
      DO J=1,INBART1
        JJ = IADR1(J)
        I = INT(ZLAT1(JJ)+90.)/5 + 1
        IF ( IDLAT1(I).EQ.0 ) IDLAT1(I) = J
        IFLAT1(I) = J
      ENDDO

      DO J=1,INBART2
        ISUITE(J) = J + NINT((ZLAT2(J)+90.)*10.)*1000000
      ENDDO
      IMODE = 0
      CALL MAN_ORDERS(IMODE,IWORK,ISUITE,INDEX,INBART2)
      DO J=1,INBART2
        IMODE=ISUITE(INDEX(J))
        IADR2(J) = MOD( IMODE , 1000000 )
      ENDDO

!  initialisation du tableau ILECRI1
!  ---------------------------------

!    = 1  le message est dans les deux fichiers
!    = 0  le message n'est que dans le fichier FCQ_BDM_CPL

      IND = 0
      DO J=1,30
        IF ( trim(CLMESB2).EQ.trim(CLTYM(J)) ) IND = J
      ENDDO
      IF ( IND.EQ.0 ) THEN
        WRITE (NULOUT,206) CLMESB2,CLTYM
        STOP
      ENDIF
      DO JI2=1,INBART2
        J2      = IADR2(JI2)
        ILAT2   = INT(ZLAT2(J2)+90.)/5 + 1
        IND_1_2 = 0
        DO JI1=IDLAT1(ILAT2),IFLAT1(ILAT2)
          J1 = IADR1(JI1)
          IF ( ITEST(IND).EQ.1 ) THEN
            IF ( ZLAT1(J1).EQ.ZLAT2(J2)       .AND.  &
     &           ZLON1(J1).EQ.ZLON2(J2)       .AND. &
     &           CLDAT1(J1).EQ.CLDAT2(J2)     .AND. &
     &           CLSID1(J1).EQ.CLSID2(J2)     .AND. &
     &           IAMEND1(J1).EQ.IAMEND2(J2)         ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ELSE IF ( ITEST(IND).EQ.2 ) THEN
            IF ( ZLAT1(J1).EQ.ZLAT2(J2)       .AND.  &
     &           ZLON1(J1).EQ.ZLON2(J2)       .AND. &
     &           CLDAT1(J1).EQ.CLDAT2(J2)     .AND. &
     &           CLSID1(J1).EQ.CLSID2(J2)     .AND. &
     &           IAMEND1(J1).EQ.IAMEND2(J2)   .AND. &
     &           IPRESS11(J1).EQ.IPRESS21(J2)       ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ELSE IF ( ITEST(IND).EQ.3 ) THEN
            IF ( ZLAT1(J1).EQ.ZLAT2(J2)       .AND.  &
     &           ZLON1(J1).EQ.ZLON2(J2)       .AND. &
     &           CLDAT1(J1).EQ.CLDAT2(J2)     .AND. &
     &           CLSID1(J1).EQ.CLSID2(J2)     .AND. &
     &           IAMEND1(J1).EQ.IAMEND2(J2)   .AND. &
     &           IPRESS11(J1).EQ.IPRESS21(J2) .AND. &
     &           IPRESS12(J1).EQ.IPRESS22(J2)       ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ELSE IF ( ITEST(IND).EQ.4 ) THEN
            IF ( ZLAT1(J1).EQ.ZLAT2(J2)       .AND.  &
     &           ZLON1(J1).EQ.ZLON2(J2)       .AND. &
     &           CLDAT1(J1).EQ.CLDAT2(J2)     .AND. &
     &           CLSID1(J1).EQ.CLSID2(J2)     .AND. &
     &           IAMEND1(J1).EQ.IAMEND2(J2)   .AND. &
     &           IPRESS11(J1).EQ.IPRESS21(J2) .AND. &
     &           IPRESS12(J1).EQ.IPRESS22(J2) .AND. &
     &           IPRESS13(J1).EQ.IPRESS23(J2)       ) THEN
              ILECRI1(J1) = 1
              IND_1_2     = J1
            ENDIF
          ENDIF
        ENDDO
        ICQ_N   = 99
        ILELA_N = -1
        IF ( IND_1_2.NE.0 ) THEN
          DO JJ=1,inbval
            IF ( ICQ_2(J2,JJ).NE.99 ) THEN
              ICQ_N(JJ) = ICQ_2(J2,JJ)
            ELSE
              ICQ_N(JJ) = ICQ_1(IND_1_2,JJ)
            ENDIF
            IF ( ILELA_2(J2,JJ).NE.-1 ) THEN
              ILELA_N(JJ) = ILELA_2(J2,JJ)
            ELSE
              ILELA_N(JJ) = ILELA_1(IND_1_2,JJ)
            ENDIF
          ENDDO
        ELSE
          DO JJ=1,inbval
            ICQ_N(JJ) = ICQ_2(J2,JJ)
            ILELA_N(JJ) = ILELA_2(J2,JJ)
          ENDDO
        ENDIF
        CLDATB       = " '                '"
        CLSIDB       = " '            '"
        CLLAT        = " 9999.99999 "
        CLLON        = " 9999.99999 "
        CLDATB(3:18) = CLDAT2(J2)
        CLSIDB(3:14) = CLSID2(J2)
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT2(J2)
        WRITE (CLLON(2:11),'(F10.5)') ZLON2(J2)
        WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND2(J2),ICQ_N(1:inbval),ILELA_N(1:inbval)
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
      DEALLOCATE ( INDEX    )
      DEALLOCATE ( ISUITE   )

!  initialisation du tableau I_ECR_CPL
!  -----------------------------------

 204  INBAPRO = INBAPRO + INBART1

      ALLOCATE ( I_ECR_PRO(INBAPRO)  )

      IF ( ALLOCATED( I_ECR_CPL ) ) THEN
        DO J=1,INBATOT
          I_ECR_PRO(J) = I_ECR_CPL(J)
        ENDDO
        DEALLOCATE( I_ECR_CPL )
      ENDIF

      DO J=1,INBART1
        I_ECR_PRO(INBATOT+J) = ILECRI1(J)
      ENDDO

      INBATOT = INBATOT + INBART1
      ALLOCATE ( I_ECR_CPL(INBATOT)  )
      DO J=1,INBAPRO
        I_ECR_CPL(J) = I_ECR_PRO(J)
      ENDDO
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

      IF ( IGOR.NE.0 ) THEN
        WRITE (NULOUT,301)
        STOP
      ENDIF

      IF ( IVAN.NE.0 ) THEN
        WRITE (NULOUT,302)
        STOP
      ENDIF

      IF ( IRENE.NE.0 ) THEN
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
 400  READ (1,*,END=402) CLFLAG1,CLMESB1,CLDATE1,INBART1,inbval
      WRITE (3,401) CLFLAG1,CLMESB1,CLDATE1,INBART1,inbval
 401  FORMAT('  ''',A5,''' ''',A20,''' ''',,A14,'''  ',I10,i8)
      INTM         = INTM + 1
      CLTM(INTM)   = CLMESB1
      INBO(INTM,1) = INBART1
      DO J=1,INBART1
        READ (1,*) ZLATF,ZLONF,CLDAT,CLSID,IAMEND,ICQ(1:inbval),ILELA(1:inbval)
        INBALU = INBALU + 1
        IF ( I_ECR_CPL(INBALU).EQ.0 ) THEN
          CLDATB(3:18) = CLDAT
          CLSIDB(3:14) = CLSID
          CLLAT        = " 9999.99999 "
          CLLON        = " 9999.99999 "
          WRITE (CLLAT(2:11),'(F10.5)') ZLATF
          WRITE (CLLON(2:11),'(F10.5)') ZLONF
          WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND,ICQ(1:inbval),ILELA(1:inbval)
          INBO(INTM,3) = INBO(INTM,3) + 1
        ENDIF
      ENDDO

      IF ( LLFIC2 ) then
	READ (2,*,END=400) CLFLAG2,CLMESB2,CLDATE2,INBART2,inbval
      endif
      IF ( CLMESB1.NE.CLMESB2 ) THEN
        LLFIC2 = .FALSE.
      ELSE
        LLFIC2 = .TRUE.
      ENDIF
      IF ( LLFIC2 ) THEN
        INBO(INTM,2) = INBART2
        DO J=1,INBART2
          READ (2,*) ZLATF,ZLONF,CLDAT,CLSID,IAMEND,ICQ(1:inbval),ILELA(1:inbval)
          CLDATB(3:18) = CLDAT
          CLSIDB(3:14) = CLSID
          CLLAT        = " 9999.99999 "
          CLLON        = " 9999.99999 "
          WRITE (CLLAT(2:11),'(F10.5)') ZLATF
          WRITE (CLLON(2:11),'(F10.5)') ZLONF
          WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND,ICQ(1:inbval),ILELA(1:inbval)
          INBO(INTM,3) = INBO(INTM,3) + 1
        ENDDO
      ENDIF

      IF ( INBO(INTM,1).GT.INBO(INTM,3) ) THEN
        DO JJ=INBO(INTM,3)+1,INBO(INTM,1)
          WRITE (3,*) CLLAT,CLLON,CLDATB,CLSIDB,IAMEND,ICQ(1:inbval),ILELA(1:inbval)
        ENDDO
      ENDIF

      GOTO 400

 402  CLOSE(1)
      CLOSE(2)
      CLOSE(3)

!--------------------------------------------------------------------------

      WRITE (NULOUT,502)
      DO J=1,inbval
        IF ( INBO(J,1).NE.0 )  &
     &    WRITE (NULOUT,503) CLTM(J),INBO(J,1),INBO(J,2),INBO(J,3)
      ENDDO
      WRITE (NULOUT,504)

      IF (LHOOK) CALL DR_HOOK('MAN_FCQ_BDM_FUS',0,ZHOOK_HANDLE)

 501  FORMAT(/,7X,32('*'),/,6X,'*    Debut de MAN_FCQ_BDM_FUS    *',/, &
     &       7X,32('*'),//)
 502  FORMAT(24X,'cmafoc_cpl     cmafoc_red     cmafoc_fus',/)
 503  FORMAT(2X,A20,3(I10,5X))
 504  FORMAT(//,7X,30('*'),/,6X,'*    Fin de MAN_FCQ_BDM_FUS    *',/, &
     &       7X,30('*'),//)

      RETURN
      END
