      SUBROUTINE ELSCOT1 (CDCONF4,KGL,PGM,POROG,PALFA,
     & PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)

!**** *ELSCOT1* - Coupling and Doubly-periodicisation on time level t1

!     Purpose : compute adresses of XT3 in  GT3
!     -------   initialize GT3
!               Relaxation and  doubly-periodicisation on time-level t1

!** Interface :
!   ----------
!              *CALL* *ELSCOT1(....)
!              Explicit arguments :
!              -------------------
!              KGL  - first y dimension in packets (input)
!              ICST
!              PGT1      : gridpoint array time t1 (generic)
!              PUT1      : zonal wind time t1
!              PVT1      : meridional wind time t1
!              PTT1      : temperature time t1
!              PQT1      : humidity time t1
!              PLT1      : liquid water time t1
!              PIT1      : ice          time t1
!              PSPD1     : pressure deparure   (nh dyn) time t1
!              PSVD1     : vertical divergence (nh dyn) time t1
!              PSVT1     : passive scalars time t1
!              PSPT1     : surface pressure time t1
!          Implicit arguments :  Plenty : dimensions, I/O control, scan
!          -------------------   control, etc
!     Method.
!     ------
!     Externals.
!     ---------
!            SC2CGAP : Compute adresses  for UT3 ... SPT3
!            ESC2R   : Put large scale fields into GT3
!            ESRLXT1 : Relaxation and Doubly-periodicisation
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        G. Radnoti   *CNRM/GMAP*    METEO-FRANCE
!         /Entirely following the structure in ELSCO by V.D. and A.J./
!     Modifications.
!     -------------
!        Original : 94-01-13
!        95-02-10 : R. Bubnova: new variables
!        Modified : 95-06-03  F90-LD
!        Modified : 96-06-11  L.D. ->AL06
!        Modified 98-06-15 : P. Le Moigne (AL09, add pointers for ozone)
!----------------------------------------------------------------------

      USE YOMCT0   , ONLY : LMESSP   ,LRUBC   ,LCANARI
      USE YOMDYN   , ONLY : NLOSP            
      USE YEMCT0   , ONLY : LEIOLS
      USE YOMDIM   , ONLY : NDLON    ,NFLEVG   ,NFPASS   ,NPROMA
      USE YEMDIM   , ONLY : NG3D3    ,NG2D3    ,NGALEF
      USE YOMSC2   , ONLY : NCIST    ,NCIEND
      USE YOMMP    , ONLY : MYSETB   ,NONL     ,NPTRFLOFF
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VDELB    ,VC

      IMPLICIT LOGICAL(L)


      REAL PUT1(NDLON,NFLEVG)
      REAL PVT1(NDLON,NFLEVG)
      REAL PTT1(NDLON,NFLEVG)
      REAL PQT1(NDLON,NFLEVG)
      REAL PLT1(NDLON,NFLEVG)
      REAL PIT1(NDLON,NFLEVG)
      REAL PSPD1(NDLON,NFLEVG)
      REAL PSVD1(NDLON,NFLEVG)
      REAL PSVT1(NDLON,NFLEVG,NFPASS)
      REAL PSPT1(NDLON)
      REAL PGM(NDLON)
      REAL POROG(NDLON)
      REAL PALFA(NDLON,NGALEF)

      CHARACTER*1 CDCONF4

      REAL ZGT3 (NDLON,NG3D3*NFLEVG+NG2D3)

      REAL ZALPH(NDLON,NFLEVG),          ZLNPR(NDLON,NFLEVG)
      REAL ZPREH(NDLON,0:NFLEVG)        
      REAL ZCP(NDLON,NFLEVG), ZR(NDLON,NFLEVG), ZKAP(NDLON,NFLEVG)
      REAL ZPHI(NDLON,0:NFLEVG),         ZDUM(NDLON,NFLEVG)
!-----------------------------------------------------------------------

      CALL TSKVAL(ITASK,IGPTSK)
      IFIELDS=NG3D3*NFLEVG+NG2D3

!------------------------------------------------------------------------
!*     2. COMPUTE ADRESSES
!        ----------------
      LLDER = .TRUE.
      IF (LCANARI)THEN
        ILT3 = 1
        IIT3 = 1
        ISPD3 = 1
        ISVD3 = 1
        ISVT3 = 1
        ISPT3 = 1
        IVIDT3 = 1
        IUT3L = 1
        IVT3L = 1
        ITT3L = 1
        ITT3M = 1
        ISPD3L = 1
        ISPD3M = 1
        ISPT3L = 1
        ISPT3M = 1
      ENDIF
!
!*Les lignes dans l'ancien appel de SC2CGAP depassaient les 72 caracteres
!*Ca passaient a la compilation car il n'y a pas d'interface pour sc2cgap
!*mais a l'execution le nombre d'arguments a l'appel etait moins que 48 !
!
      CALL SC2CGAP(IVORT3,IVIDT3,IUT3,IVT3,IUT3L,IVT3L,
     & IHVT3,ITT3,IQT3,IO3T3,ILT3,IIT3,ISPD3,ISVD3,IHVT3L,ITT3L,
     & IQT3L,IO3T3L,ILT3L,IIT3L,ISPD3L,ISVD3L,IHVT3M,ITT3M,
     & IQT3M,IO3T3M,ILT3M,IIT3M,ISPD3M,ISVD3M,ISVT3,ISVT3L,
     & ISVT3M,ISPT3,ISPT3L,ISPT3M,IEVT3,IAT3,INUL,INUL,INUL,
     & IFIELDS,IFLDSFLT,LLDER,.FALSE.,.FALSE.,1,NFLEVG)
!-----------------------------------------------------------------------
!*     3. INITIALIZE GT3
!        --------------

      ITIMLEV=1
      CALL ESC2R(ITIMLEV,LEIOLS,KGL,IFIELDS,ZGT3,NDLON)

!-----------------------------------------------------------------------
!*     4. RELAXATION AND DOUBLY PERIODICISATION
!        -------------------------------------

!          4.1  INTERFACE TO GLOBAL RELAXATION COEFFICIENT ARRAY
!               --------------------------------------------------

!          4.2  RELAXATION
!               ----------
      IF (LMESSP) THEN
        IST =1
        IEND=NONL(NPTRFLOFF+KGL,MYSETB)
      ELSE
!jfe        IST =NCIST(KGL)-1
!jfe        IEND=NCIEND(KGL)-1
        IFIN=NPROMA/NDLON
        IST = 1
        IEND=NCIEND(KGL)-NCIST(KGL)+1
      ENDIF
      IF (CDCONF4.EQ.'N'.AND.LRUBC) THEN
        DO JROF=IST,IEND
          ZPREH(JROF,NFLEVG)=ZGT3(JROF,ISPT3)
          IF(ZGT3(JROF,ISPT3).EQ.0.) THEN
            ZPREH(JROF,NFLEVG)=ZGT3(IST,ISPT3)
          ENDIF
          ZPHI(JROF,NFLEVG)=POROG(JROF)
        ENDDO
        IF(NLOSP.EQ.0) THEN                    
          DO JROF=IST,IEND
            ZPREH(JROF,NFLEVG)=EXP(ZPREH(JROF,NFLEVG))
          ENDDO
        ENDIF

        CALL GPPREH(NDLON,IST,IEND,NFLEVG,VAH,VBH,ZPREH)
        CALL GPXYB(NDLON,IST,IEND,NFLEVG,VDELB,VC,
     &             ZPREH,ZDUM,ZDUM,ZLNPR,ZALPH,
     &             ZDUM,ZDUM,ZDUM)
        CALL GPRCP(NDLON,IST,IEND,NFLEVG,ZGT3(1,IQT3),ZGT3(1,IIT3),
     &             ZGT3(1,ILT3),ZCP,ZR,ZKAP)
        CALL GPGEO(NDLON,IST,IEND,NFLEVG,ZPHI,ZDUM,
     &             ZGT3(1,ITT3),ZR,ZLNPR,ZALPH)
        ZGT3(:,ISPT3)=ZPHI(:,0)
      ENDIF
      CALL ESRLXT1(CDCONF4,NDLON,IST,IEND,NFLEVG,NGALEF
     & ,PALFA,PGM
     & ,ZGT3(1,IUT3),ZGT3(1,IVT3),ZGT3(1,ITT3),ZGT3(1,IQT3)
     & ,ZGT3(1,ILT3),ZGT3(1,IIT3),ZGT3(1,ISPD3),ZGT3(1,ISVD3)
     & ,ZGT3(1,ISVT3),ZGT3(1,ISPT3),ZGT3(1,IVIDT3),ZGT3(1,IUT3L)
     & ,ZGT3(1,IVT3L),ZGT3(1,ITT3L),ZGT3(1,ITT3M),ZGT3(1,ISPD3L)
     & ,ZGT3(1,ISPD3M),ZGT3(1,ISPT3L),ZGT3(1,ISPT3M)
     & ,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)


!---------------------------------------------------------------

      RETURN
      END SUBROUTINE ELSCOT1
