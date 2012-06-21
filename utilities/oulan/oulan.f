# 1 "ext_acar.f"
      SUBROUTINE EXT_ACAR(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                    PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_acar.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_acar.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_acar.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_acar.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_acar.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_acar.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_acar.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_acar.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_acar.f"
C
      PARAMETER ( JP_NBX_PAR = 5        , JP_LN_STRUCT = 42            )
C
      CHARACTER  CLLAT            *  12 , CLLON                    *  12
      CHARACTER  CDTYPM           *  10
C
      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS             *  20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE              *  14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)        *  15
      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(6,KNBMESS)    *  80
      CHARACTER  CL_AUTORISATION  *  30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      INTEGER    I_CQ_BDM(JP_LN_STRUCT,KNBMESS)
      REAL       Z_DONNEES(JP_LN_STRUCT,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)


# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 37 "ext_acar.f"

      KNBMECR = 0
      KPLEIN  = 0
C
      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
C
C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(6,J2) = '                              '//
     S '                                                     '
         DO J1=1,JP_LN_STRUCT
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
C
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
         DO 202 JO=1,I_NB_MESS
         IF ( (Z_DONNEES(23,JO).EQ.RABSI.OR.I_CQ_BDM(23,JO).EQ.2) .AND.
     S        (Z_DONNEES(41,JO).EQ.RABSI.OR.I_CQ_BDM(41,JO).EQ.2)
     S      ) GOTO 202
C
         IRLN    = NABSO
         IOTP    = NABSO
         IOCH    = NABSO
         ZLAT    = RABSO
         ZLON    = RABSO
         IDAT    = NABSO
         IETM    = NABSO
         ZALT    = RABSO
         INLV    = NABSO
         IRFL    = 11111
         ISTD    = 0
         CLINDIC = 12H '        '
         CLLAT   = 12H
         CLLON   = 12H
         ICQLAT  = 1
         ICQLON  = 1
         ICQDAT  = 1
         ICQETM  = 1
         ICQALT  = 1
C
            DO 201 JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
 201        CONTINUE
C
C  Saisie de la locomotive
C
         IOTP = NAIREP
         ZLAT = Z_DONNEES(20,JO)
         ZLON = Z_DONNEES(21,JO)
         IF ( I_CQ_BDM(20,JO).EQ.2 .OR. I_CQ_BDM(21,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         IZERO   = 0
         IPHVOL  = 7
         ISYSNAV = 7
         IF (Z_DONNEES(22,JO).NE.RABSI) IPHVOL  = NINT(Z_DONNEES(22,JO))
         IF ( IPHVOL.NE.3 .AND. IPHVOL.NE.4 .AND. IPHVOL.NE.5 .AND.
     S        IPHVOL.NE.6 ) IPHVOL = 7
         IF (Z_DONNEES(9,JO).NE.RABSI) ISYSNAV = NINT(Z_DONNEES(9,JO))
         CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,ISYSNAV,IPHVOL,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES(15,JO) ) * 10000  +
     S          NINT( Z_DONNEES(16,JO) ) * 100    +
     S          NINT( Z_DONNEES(17,JO) )
         IETM = NINT( Z_DONNEES(18,JO) ) * 10000  +
     S          NINT( Z_DONNEES(19,JO) ) * 100
         IF ( Z_DONNEES(39,JO).NE.RABSI )
     S      IETM = IETM + NINT( Z_DONNEES(39,JO) )
         IVALCL = NINT( Z_DONNEES(2,JO) )
         INOCL  = IVALCL / 1000
         ILNCL  = MOD( IVALCL , 1000 )
C
            IF ( ILNCL.GE.8 ) THEN
               CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
            ELSE
               CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
            ENDIF
C
         IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(20,JO))
         IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(21,JO))
         IF ( I_CQ_BDM(15,JO).NE.NABSI .AND. I_CQ_BDM(16,JO).NE.NABSI
     S        .AND. I_CQ_BDM(17,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(15,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM(16,JO)) ,
     S                           INCQ(I_CQ_BDM(17,JO)) ) )
         IF ( I_CQ_BDM(18,JO).NE.NABSI .AND. I_CQ_BDM(19,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(18,JO)),INCQ(I_CQ_BDM(19,JO)))
         IF ( I_CQ_BDM(39,JO).NE.NABSI )
     S      ICQETM = MAX0( ICQETM , INCQ(I_CQ_BDM(39,JO)) )
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(7,JO).NE.RABSI )
     S   ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres

         IF ( Z_DONNEES(23,JO).NE.RABSI.AND.I_CQ_BDM(23,JO).NE.2 ) THEN
            ZPRESS = Z_DONNEES(23,JO)
            ICQCV  = 3
            IF ( I_CQ_BDM(23,JO).NE.NABSI ) ICQCV = I_CQ_BDM(23,JO)
            IPOCV  = 12
         ELSE IF ( Z_DONNEES(41,JO).NE.RABSI .AND.
     S             I_CQ_BDM(41,JO).NE.2            ) THEN
            ZPRESS = Z_DONNEES(41,JO)
            ICQCV  = 3
            IF ( I_CQ_BDM(41,JO).NE.NABSI ) ICQCV = I_CQ_BDM(41,JO)
            IPOCV  = 13
         ELSE
            GOTO 202
         ENDIF
C
         INBP = 0
C
C  temperature
C
            IF ( Z_DONNEES(30,JO).NE.RABSI .AND.
     S           I_CQ_BDM(30,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(8)
               ZPOB(INBP) = ZPRESS
               ZVAR(INBP) = Z_DONNEES(30,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(30,JO).NE.NABSI ) ICQPA = I_CQ_BDM(30,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,IPOCV)
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(25,JO).NE.RABSI .AND.
     S           Z_DONNEES(26,JO).NE.RABSI .AND.
     S           Z_DONNEES(25,JO).NE.400.   .AND.
     S           I_CQ_BDM(25,JO).NE.2       .AND.
     S           I_CQ_BDM(26,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(1)
               ZPOB(INBP) = ZPRESS
               ZPRL(INBP) = Z_DONNEES(26,JO)
               ZVAR(INBP) = Z_DONNEES(25,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(25,JO).NE.NABSI ) ICQPA = I_CQ_BDM(25,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,IPOCV)
            ENDIF
C
         INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + 1
            ENDIF
C
 202     CONTINUE
C
C-----------------------------------------------------------------------
C
 300  RETURN
      END
# 1 "ext_airep.f"
      SUBROUTINE EXT_AIREP(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_airep.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_airep.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_airep.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_airep.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_airep.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_airep.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_airep.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_airep.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_airep.f"

      PARAMETER ( JP_NBX_PAR = 5      )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(30,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(30,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)


# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 36 "ext_airep.f"

      EW(T) = EXP( 60.22274788372                                    -
     S             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -
     S             ( 6822.400210096 -
     S               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -
     S             ALOG(T)*( 5.139266694451 -
     S               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
         DO J1=1,30
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
         DO 202 JO=1,I_NB_MESS
         IF ( Z_DONNEES(16,JO).EQ.RABSI .OR.
     S        I_CQ_BDM(16,JO).EQ.2            ) GOTO 202
C
         IRLN    = NABSO
         IOTP    = NABSO
         IOCH    = NABSO
         ZLAT    = RABSO
         ZLON    = RABSO
         IDAT    = NABSO
         IETM    = NABSO
         ZALT    = RABSO
         INLV    = NABSO
         IRFL    = 11111
         ISTD    = 0
         CLINDIC = 12H '        '
         CLLAT   = 12H
         CLLON   = 12H
         ICQLAT  = 1
         ICQLON  = 1
         ICQDAT  = 1
         ICQETM  = 1
         ICQALT  = 1
C
            DO 201 JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
 201        CONTINUE
C
C  Saisie de la locomotive
C
         IOTP = NAIREP
         ZLAT = Z_DONNEES(13,JO)
         ZLON = Z_DONNEES(14,JO)
         IF ( I_CQ_BDM(13,JO).EQ.2 .OR. I_CQ_BDM(14,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         IZERO   = 0
         IPHVOL  = 7
         ISYSNAV = 7
         IF (Z_DONNEES(15,JO).NE.RABSI) IPHVOL  = NINT(Z_DONNEES(15,JO))
         IF ( IPHVOL.NE.3 .AND. IPHVOL.NE.4 .AND. IPHVOL.NE.5 .AND.
     S        IPHVOL.NE.6 ) IPHVOL = 7
         IF (Z_DONNEES( 2,JO).NE.RABSI) ISYSNAV = NINT(Z_DONNEES( 2,JO))
         CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,ISYSNAV,IPHVOL,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES( 8,JO) ) * 10000  +
     S          NINT( Z_DONNEES( 9,JO) ) * 100    +
     S          NINT( Z_DONNEES(10,JO) )
         IETM = NINT( Z_DONNEES(11,JO) ) * 10000  +
     S          NINT( Z_DONNEES(12,JO) ) * 100
         IVALCL = NINT( Z_DONNEES(1,JO) )
         INOCL  = IVALCL / 1000
         ILNCL  = MOD( IVALCL , 1000 )
C
            IF ( ILNCL.GE.8 ) THEN
               CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
            ELSE
               CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
            ENDIF
C
         ZALT = Z_DONNEES(16,JO)
C
         IF ( I_CQ_BDM(13,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(13,JO))
         IF ( I_CQ_BDM(14,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(14,JO))
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(16,JO))
         IF ( I_CQ_BDM(8,JO).NE.NABSI .AND. I_CQ_BDM(9,JO).NE.NABSI
     S        .AND. I_CQ_BDM(10,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(8,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM( 9,JO)) ,
     S                           INCQ(I_CQ_BDM(10,JO)) ) )
         IF ( I_CQ_BDM(11,JO).NE.NABSI .AND. I_CQ_BDM(12,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(11,JO)),INCQ(I_CQ_BDM(12,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT

         IF ( Z_DONNEES(6,JO).NE.RABSI )
     S   ISTD = INT(Z_DONNEES(6,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres

         ZPRESS = Z_DONNEES(16,JO)
         ICQCV  = 3
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQCV  = I_CQ_BDM(16,JO)
         INBP   = 0
C
C  temperature
C
            IF ( Z_DONNEES(17,JO).NE.RABSI .AND.
     S           I_CQ_BDM(17,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(8)
               ZPOB(INBP) = ZPRESS
               ZVAR(INBP) = Z_DONNEES(17,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(17,JO).NE.NABSI ) ICQPA = I_CQ_BDM(17,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,13)
            ENDIF
C
C  humidite relative via la temperature du point de rosee
C
         ZT  = RABSI
         ZTD = RABSI
C
            IF ( Z_DONNEES(17,JO).NE.RABSI .AND.
     S           Z_DONNEES(18,JO).NE.RABSI .AND.
     S           I_CQ_BDM(17,JO).NE.2       .AND.
     S           I_CQ_BDM(18,JO).NE.2       .AND.
     S           Z_DONNEES(18,JO).LE.Z_DONNEES(17,JO) ) THEN
               ZT   = Z_DONNEES(17,JO)
               ZTD  = Z_DONNEES(18,JO)
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(5)
               ZPOB(INBP) = ZPRESS
               ZVAR(INBP) = NINT( 100. * ( EW( ZTD ) / EW( ZT ) ) )
               ICQPA      = 3
               IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPA = I_CQ_BDM(18,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,13)
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(20,JO).NE.RABSI .AND.
     S           Z_DONNEES(21,JO).NE.RABSI .AND.
     S           Z_DONNEES(20,JO).NE.400.   .AND.
     S           I_CQ_BDM(20,JO).NE.2       .AND.
     S           I_CQ_BDM(21,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(1)
               ZPOB(INBP) = ZPRESS
               ZPRL(INBP) = Z_DONNEES(21,JO)
               ZVAR(INBP) = Z_DONNEES(20,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQPA = I_CQ_BDM(20,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,13)
            ENDIF
C
         INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + 1
            ENDIF
C
 202     CONTINUE
C
C-----------------------------------------------------------------------
C
 300  RETURN
      END
# 1 "ext_bathy.f"
      SUBROUTINE EXT_BATHY(KLON,KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_bathy.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_bathy.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_bathy.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_bathy.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_bathy.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_bathy.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_bathy.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_bathy.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_bathy.f"
C
      PARAMETER ( JP_NBX_PAR = 5      )
C
      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10
C
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(KLON,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(KLON,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 36 "ext_bathy.f"

      KNBMECR = 0
      KPLEIN  = 0
C
      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
      ICQUN   = 1
C
C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
         DO J1=1,KLON
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
         DO 202 JO=1,I_NB_MESS
         IRLN    = NABSO
         IOTP    = NABSO
         IOCH    = NABSO
         ZLAT    = RABSO
         ZLON    = RABSO
         IDAT    = NABSO
         IETM    = NABSO
         ZALT    = RABSO
         INLV    = NABSO
         IRFL    = 11111
         ISTD    = 0
         CLINDIC = 12H '        '
         CLLAT   = 12H
         CLLON   = 12H
         ICQLAT  = 1
         ICQLON  = 1
         ICQDAT  = 1
         ICQETM  = 1
         ICQALT  = 1
C
            DO 201 JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
 201        CONTINUE
C
C  Saisie de la locomotive
C
         IOTP = NDRIBU
         ZLAT = Z_DONNEES(16,JO)
         ZLON = Z_DONNEES(17,JO)
         IF ( I_CQ_BDM(16,JO).EQ.2 .OR. I_CQ_BDM(17,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         ITYPSTA = 3
         IZERO   = 0
         CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPSTA,IZERO,IZERO,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES(11,JO) ) * 10000  +
     S          NINT( Z_DONNEES(12,JO) ) * 100    +
     S          NINT( Z_DONNEES(13,JO) )
         IETM = NINT( Z_DONNEES(14,JO) ) * 10000  +
     S          NINT( Z_DONNEES(15,JO) ) * 100
C
            IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
               IVALCL = NINT( Z_DONNEES(1,JO) )
               INOCL  = IVALCL / 1000
               ILNCL  = MOD( IVALCL , 1000 )
C
                  IF ( ILNCL.GE.8 ) THEN
                     CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
                  ELSE
                     CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
                  ENDIF
C
            ELSE
               IZOMM  = 0
               ISZOMM = 0
               IDBUOY = 0
C
                  IF ( Z_DONNEES(2,JO).NE.RABSI ) THEN
                     IZOMM = NINT(Z_DONNEES(2,JO))
                     IF ( IZOMM.EQ.0 ) IZOMM = 7
                  ENDIF
C
               IF ( Z_DONNEES(3,JO).NE.RABSI )
     S            ISZOMM = NINT(Z_DONNEES(3,JO))
               IF ( Z_DONNEES(4,JO).NE.RABSI )
     S            IDBUOY = NINT(Z_DONNEES(4,JO))
               IINDIC = IZOMM*10000 + ISZOMM*1000 + IDBUOY
               WRITE (CLINDIC(3:7),'(I5.5)') IINDIC
            ENDIF
C
         ZALT = RABSO
C
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(16,JO))
         IF ( I_CQ_BDM(17,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(17,JO))
         IF ( I_CQ_BDM(11,JO).NE.NABSI .AND. I_CQ_BDM(12,JO).NE.NABSI
     S        .AND. I_CQ_BDM(13,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(11,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM(12,JO)) ,
     S                           INCQ(I_CQ_BDM(13,JO)) ) )
         IF ( I_CQ_BDM(14,JO).NE.NABSI .AND. I_CQ_BDM(15,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(14,JO)),INCQ(I_CQ_BDM(15,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(8,JO).NE.RABSI )
     S      ISTD = INT(Z_DONNEES(8,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         ZPSTA = RABSO
         ICQCV = 3
         INBP  = 0
C
            IF (CDTYPM.EQ.'BATHY     ' ) THEN
               IDDD  = 18
               IDFF  = 19
               IDTSM = 23
            ELSE IF ( CDTYPM.EQ.'TESAC     ' ) THEN
               IDDD  = 19
               IDFF  = 20
               IDTSM = 24
            ENDIF
C
C
C  temperature a 2m
C
            IF ( Z_DONNEES(21,JO).NE.RABSI .AND.
     S           I_CQ_BDM(21,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(10)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(21,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQPA = I_CQ_BDM(21,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(IDDD,JO).NE.RABSI .AND.
     S           Z_DONNEES(IDFF,JO).NE.RABSI .AND.
     S           Z_DONNEES(IDDD,JO).NE.400.   .AND.
     S           I_CQ_BDM(IDDD,JO).NE.2       .AND.
     S           I_CQ_BDM(IDFF,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(56)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = Z_DONNEES(IDFF,JO)
               ZVAR(INBP) = Z_DONNEES(IDDD,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(IDDD,JO).NE.NABSI )
     S            ICQPA = I_CQ_BDM(IDDD,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  temperature de surface de la mer
C
            IF ( Z_DONNEES(IDTSM+1,JO).EQ.0.     .AND.
     S           Z_DONNEES(IDTSM+2,JO).NE.RABSI .AND.
     S           I_CQ_BDM(IDTSM+1,JO).NE.2       .AND.
     S           I_CQ_BDM(IDTSM+2,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(12)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(IDTSM+2,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(IDTSM+2,JO).NE.NABSI )
     S            ICQPA = I_CQ_BDM(IDTSM+2,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
         INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + INBP
            ENDIF
C
 202     CONTINUE
C
C-----------------------------------------------------------------------
C
 300  RETURN
      END
# 1 "ext_buoy.f"
      SUBROUTINE EXT_BUOY(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                    PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_buoy.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_buoy.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_buoy.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_buoy.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_buoy.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_buoy.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_buoy.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_buoy.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_buoy.f"
C
      PARAMETER ( JP_NBX_PAR = 10     )
C
      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10
C
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(700,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(700,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 36 "ext_buoy.f"

      EW(T) = EXP( 60.22274788372                                    -
     S             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -
     S             ( 6822.400210096 -
     S               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -
     S             ALOG(T)*( 5.139266694451 -
     S               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )
C
      KNBMECR = 0
      KPLEIN  = 0
C
      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
      ICQUN   = 1
C
C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
         DO J1=1,700
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
         DO 202 JO=1,I_NB_MESS
         IRLN    = NABSO
         IOTP    = NABSO
         IOCH    = NABSO
         ZLAT    = RABSO
         ZLON    = RABSO
         IDAT    = NABSO
         IETM    = NABSO
         ZALT    = RABSO
         INLV    = NABSO
         IRFL    = 11111
         ISTD    = 0
         CLINDIC = 12H '        '
         CLLAT   = 12H
         CLLON   = 12H
         ICQLAT  = 1
         ICQLON  = 1
         ICQDAT  = 1
         ICQETM  = 1
         ICQALT  = 1
C
            DO 201 JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
 201        CONTINUE
C
C  Saisie de la locomotive
C
         IOTP = NDRIBU
         ZLAT = Z_DONNEES(18,JO)
         ZLON = Z_DONNEES(19,JO)
         IF ( I_CQ_BDM(18,JO).EQ.2 .OR. I_CQ_BDM(19,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         ITYPSTA = 3
         IZERO   = 0
         IF (Z_DONNEES(12,JO).NE.RABSI) ITYPSTA = NINT(Z_DONNEES(12,JO))
         CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPSTA,IZERO,IZERO,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES(13,JO) ) * 10000  +
     S          NINT( Z_DONNEES(14,JO) ) * 100    +
     S          NINT( Z_DONNEES(15,JO) )
         IETM = NINT( Z_DONNEES(16,JO) ) * 10000  +
     S          NINT( Z_DONNEES(17,JO) ) * 100
C
         IZOMM  = 0
         ISZOMM = 0
         IDBUOY = 0
C
            IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
               IZOMM = NINT( Z_DONNEES(1,JO) )
               IF ( IZOMM.EQ.0 ) IZOMM = 7
            ENDIF
C
         IF ( Z_DONNEES(2,JO).NE.RABSI ) ISZOMM = NINT(Z_DONNEES(2,JO))
         IF ( Z_DONNEES(3,JO).NE.RABSI ) IDBUOY = NINT(Z_DONNEES(3,JO))
         IINDIC = IZOMM*10000 + ISZOMM*1000 + IDBUOY
         WRITE (CLINDIC(3:7),'(I5.5)') IINDIC
         ZALT = RABSO
C
         IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(18,JO))
         IF ( I_CQ_BDM(19,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(19,JO))
         IF ( I_CQ_BDM(13,JO).NE.NABSI .AND. I_CQ_BDM(14,JO).NE.NABSI
     S        .AND. I_CQ_BDM(15,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(13,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM(14,JO)) ,
     S                           INCQ(I_CQ_BDM(15,JO)) ) )
         IF ( I_CQ_BDM(16,JO).NE.NABSI .AND. I_CQ_BDM(17,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(16,JO)),INCQ(I_CQ_BDM(17,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(7,JO).NE.RABSI )
     S      ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         ZPSTA = RABSO
         ZPMER = RABSO
         ICQCV = 3
C
            IF ( Z_DONNEES(25,JO).NE.RABSI .AND.
     S           I_CQ_BDM(25,JO).NE.2             ) THEN
               ZPSTA = Z_DONNEES(25,JO)
               ICQCV = 3
               IF ( I_CQ_BDM(25,JO).NE.NABSI ) ICQCV = I_CQ_BDM(25,JO)
            ELSE IF ( Z_DONNEES(26,JO).NE.RABSI .AND.
     S                I_CQ_BDM(26,JO).NE.2             ) THEN
               ZPMER = Z_DONNEES(26,JO)
               ZPSTA = - ZPMER
               ICQCV = 3
               IF ( I_CQ_BDM(26,JO).NE.NABSI ) ICQCV = I_CQ_BDM(26,JO)
            ENDIF
C
         INBP = 0
C
C  geopotentiel
C
            IF ( ( Z_DONNEES(25,JO).NE.RABSI .AND.
     S             I_CQ_BDM(25,JO).NE.2             ) .OR.
     S           ( Z_DONNEES(26,JO).NE.RABSI .AND.
     S             I_CQ_BDM(26,JO).NE.2             )      ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(3)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = 0.
               ICQPA = 3
C
                  IF ( ZPSTA.GE.0. .AND. I_CQ_BDM(25,JO).NE.NABSI ) THEN
                     ICQPA = I_CQ_BDM(25,JO)
                  ELSE IF ( I_CQ_BDM(26,JO).NE.NABSI ) THEN
                     ICQPA = I_CQ_BDM(26,JO)
                  ENDIF
C
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  temperature a 2m
C
            IF ( Z_DONNEES(31,JO).NE.RABSI .AND.
     S           I_CQ_BDM(31,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(10)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(31,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(31,JO).NE.NABSI ) ICQPA = I_CQ_BDM(31,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  humidite a 2m via la temperature du point de rosee a 2m
C
         ZT  = RABSI
         ZTD = RABSI
C
            IF ( Z_DONNEES(31,JO).NE.RABSI .AND.
     S           Z_DONNEES(32,JO).NE.RABSI .AND.
     S           I_CQ_BDM(31,JO).NE.2       .AND.
     S           I_CQ_BDM(32,JO).NE.2       .AND.
     S           Z_DONNEES(32,JO).LE.Z_DONNEES(31,JO) ) THEN
               ZT   = Z_DONNEES(31,JO)
               ZTD  = Z_DONNEES(32,JO)
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(11)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = NINT( 100. * ( EW(ZTD) / EW(ZT) ) )
               ICQPA      = 3
               IF ( I_CQ_BDM(32,JO).NE.NABSI ) ICQPA = I_CQ_BDM(32,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(29,JO).NE.RABSI .AND.
     S           Z_DONNEES(30,JO).NE.RABSI .AND.
     S           Z_DONNEES(29,JO).NE.400.   .AND.
     S           I_CQ_BDM(29,JO).NE.2       .AND.
     S           I_CQ_BDM(30,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(56)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = Z_DONNEES(30,JO)
               ZVAR(INBP) = Z_DONNEES(29,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(29,JO).NE.NABSI ) ICQPA = I_CQ_BDM(29,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  temperature de surface de la mer
C
            IF ( Z_DONNEES(36,JO).NE.RABSI .AND.
     S           I_CQ_BDM(36,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(12)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(36,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(36,JO).NE.NABSI ) ICQPA = I_CQ_BDM(36,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
         INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + INBP
            ENDIF
C
 202     CONTINUE
C
C-----------------------------------------------------------------------
C
 300  RETURN
      END
# 1 "ext_ers1.f"
      SUBROUTINE EXT_ERS1(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                    PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_ers1.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_ers1.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_ers1.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_ers1.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_ers1.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_ers1.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_ers1.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_ers1.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_ers1.f"
C
      PARAMETER ( JP_NBX_PAR = 30      , JP_DIM_STRUCT = 59*361       )
C
      CHARACTER  CLLAT            * 12 , CLLON                     * 12
      CHARACTER  CDTYPM           * 10
C
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(JP_DIM_STRUCT,KNBMESS)
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER CLINDIC*12
      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER   INCQ(0:3),ICODL(0:3),ICODC(0:18)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 38 "ext_ers1.f"

      IMXMDEM = KNBMECR
      KNBMECR = 0
      KPLEIN  = 0
C
      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
      ICODL(0) = 0
      ICODL(1) = 1
      ICODL(2) = 0
      ICODL(3) = 0
C
      ICODC( 0) = 1
      ICODC( 1) = 0
      ICODC( 2) = 0
      ICODC( 3) = 1
      ICODC( 4) = 0
      ICODC( 5) = 0
      ICODC( 6) = 0
      ICODC( 7) = 1
      ICODC( 8) = 0
      ICODC( 9) = 0
      ICODC(10) = 0
      ICODC(11) = 1
      ICODC(12) = 0
      ICODC(13) = 0
      ICODC(14) = 0
      ICODC(15) = 1
      ICODC(16) = 0
      ICODC(17) = 0
      ICODC(18) = 0
C
      ICQUN     = 1

C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS
      I_NB_MESS_DEM       = KNBMECR
C
      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
        DO J1=1,JP_DIM_STRUCT
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
      PRINT *,' I_NB_MESS ',i_nb_mess
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 400
         ENDIF
C
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
      DO 209 JOP=1,I_NB_MESS
        IMDT = (JOP-1)*361
        IFIN = 361
        IYET = IMXMDEM - IMDT
        IF ( IYET.LT.361 ) IFIN = IYET
        ILAV = 0
        DO 208 JO=1,IFIN
          INOL = (JO-1)/19 + 1
          IF ( INOL.NE.ILAV ) THEN
            ILAV  = INOL
            INBLT = INBLT + 1
          ENDIF
          ILR = MOD( INBLT , 4 )
          ICR = MOD( JO , 19 )
          IF ( ICODL(ILR).NE.1 .OR. ICODC(ICR).NE.1 ) GOTO 208
          JOD = (JO-1)*59
          IRLN      = NABSO
          IOTP      = NABSO
          IOCH      = NABSO
          ZLAT      = RABSO
          ZLON      = RABSO
          IDAT      = NABSO
          IETM      = NABSO
          ZALT      = RABSO
          INLV      = NABSO
          IRFL      = 11111
          ISTD      = 0
          CLINDIC   = 12H '        '
          CLLAT     = 12H
          CLLON     = 12H
          ICQLAT    = 1
          ICQLON    = 1
          ICQDAT    = 1
          ICQETM    = 1
          ICQALT    = 1
C
          DO JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
          ENDDO
C
C  Saisie de la locomotive
C
         IOTP = NSCATT
         ZLAT = Z_DONNEES(JOD+35,JOP)
         ZLON = Z_DONNEES(JOD+36,JOP)
         IF ( I_CQ_BDM(JOD+35,JOP).EQ.2 .OR.
     &        I_CQ_BDM(JOD+36,JOP).EQ.2 ) GOTO 208
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
C
         CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,IZERO,
     &                     IZERO,IZERO,IZERO,ZLAT,IOCH)
C
         IDAT = NINT( Z_DONNEES(JOD+29,JOP) ) * 10000  +
     &          NINT( Z_DONNEES(JOD+30,JOP) ) * 100    +
     &          NINT( Z_DONNEES(JOD+31,JOP) )
         IETM = NINT( Z_DONNEES(JOD+32,JOP) ) * 10000  +
     &          NINT( Z_DONNEES(JOD+33,JOP) ) * 100    +
     &          NINT( Z_DONNEES(JOD+34,JOP) )
C
            IF ( Z_DONNEES(JOD+2,JOP).NE.RABSI ) THEN
               IINDIC = NINT( Z_DONNEES(JOD+2,JOP) )
               WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
            ELSE
               GOTO 208
            ENDIF
C
         IF ( I_CQ_BDM(JOD+35,JOP).NE.NABSI )
     &     ICQLAT = INCQ(I_CQ_BDM(JOD+35,JOP))
         IF ( I_CQ_BDM(JOD+36,JOP).NE.NABSI )
     &     ICQLON = INCQ(I_CQ_BDM(JOD+36,JOP))
         IF ( I_CQ_BDM(JOD+29,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+30,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+31,JOP).NE.NABSI )
     &      ICQDAT = MAX0( INCQ(I_CQ_BDM(JOD+29,JOP)) ,
     &                     MAX0( INCQ(I_CQ_BDM(JOD+30,JOP)) ,
     &                           INCQ(I_CQ_BDM(JOD+31,JOP)) ) )
         IF ( I_CQ_BDM(JOD+32,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+33,JOP).NE.NABSI .AND.
     &        I_CQ_BDM(JOD+34,JOP).NE.NABSI )
     &      ICQETM = MAX0( INCQ(I_CQ_BDM(JOD+32,JOP)) ,
     &                     MAX0( INCQ(I_CQ_BDM(JOD+33,JOP)) ,
     &                           INCQ(I_CQ_BDM(JOD+34,JOP)) ) )
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &          ICQLAT
C
         IF ( Z_DONNEES(JOD+10,JOP).NE.RABSI )
     &      ISTD = INT(Z_DONNEES(JOD+10,JOP)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         INBP  = 0
         ICQCV = 3
         ICQPA = 3
C
C  direction et force du vent
C
         IF ( Z_DONNEES(JOD+55,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+56,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+55,JOP).NE.400.    .AND.
     &        I_CQ_BDM(JOD+55,JOP).NE.2        .AND.
     &        I_CQ_BDM(JOD+56,JOP).NE.2        .AND.
     &        NINT(Z_DONNEES(JOD+59,JOP)).EQ.0       ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(62)
            ZPRL(INBP) = Z_DONNEES(JOD+55,JOP)
            ZVAR(INBP) = Z_DONNEES(JOD+56,JOP)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
         ENDIF
C
         IF ( Z_DONNEES(JOD+57,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+58,JOP).NE.RABSI   .AND.
     &        Z_DONNEES(JOD+57,JOP).NE.400.    .AND.
     &        I_CQ_BDM(JOD+57,JOP).NE.2        .AND.
     &        I_CQ_BDM(JOD+58,JOP).NE.2        .AND.
     &        NINT(Z_DONNEES(JOD+59,JOP)).EQ.0       ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(62)
            ZPRL(INBP) = Z_DONNEES(JOD+57,JOP)
            ZVAR(INBP) = Z_DONNEES(JOD+58,JOP)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
         ENDIF
C
 207     INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + 1
            ENDIF
C
 208    CONTINUE
C
 209  CONTINUE
C
      IF ( KNBMECR.EQ.I_NB_MESS_DEM ) KPLEIN = KNBMECR
C
C-----------------------------------------------------------------------
C
C  Impressions
C  -----------
C
 300  CONTINUE
C
C-----------------------------------------------------------------------
C
 400  RETURN
      END
# 1 "ext_pilot.f"
      SUBROUTINE EXT_PILOT(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_pilot.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_pilot.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_pilot.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_pilot.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_pilot.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_pilot.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_pilot.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_pilot.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_pilot.f"

      PARAMETER ( JP_NBX_PAR = 10000  )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_AUTORISATION  * 30
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(1200,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(1200,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)


# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 36 "ext_pilot.f"

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '

      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS

      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE

      DO J2=1,KNBMESS
        CL_DONNEES(1,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(2,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(3,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(4,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(5,J2) = '                              '//
     S    '                                                     '
        DO J1=1,1200
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                       CL_MAX_DATE , CL_AUTORISATION ,
     &                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     &                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     &                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     &                       I_NBRE_STAT , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     &        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &             ' I_CODE_RETOUR_EXT = ',I2,/)
            RETURN
         ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      OBS_BCLE: DO JO=1,I_NB_MESS
        IRLN    = NABSO
        IOTP    = NABSO
        IOCH    = NABSO
        ZLAT    = RABSO
        ZLON    = RABSO
        IDAT    = NABSO
        IETM    = NABSO
        ZALT    = RABSO
        INLV    = NABSO
        IRFL    = 11111
        ISTD    = 0
        CLINDIC = 12H '        '
        CLLAT   = 12H
        CLLON   = 12H
        ICQLAT  = 1
        ICQLON  = 1
        ICQDAT  = 1
        ICQETM  = 1
        ICQALT  = 1

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NPILOT
        ZLAT = Z_DONNEES(19,JO)
        ZLON = Z_DONNEES(20,JO)
        IF ( I_CQ_BDM(19,JO).EQ.2 .OR. I_CQ_BDM(20,JO).EQ.2 )
     &    CYCLE OBS_BCLE
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH    = 0
        IZERO   = 0
        ITYPMES = 15
        IF (Z_DONNEES(12,JO).NE.RABSI) ITYPMES = NINT(Z_DONNEES(12,JO))
        CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPMES,IZERO,IZERO,IZERO,
     &                    IZERO,IZERO,IZERO,ZLAT,IOCH)
        IDAT = NINT( Z_DONNEES(14,JO) ) * 10000  +
     &         NINT( Z_DONNEES(15,JO) ) * 100    +
     &         NINT( Z_DONNEES(16,JO) )
        IETM = NINT( Z_DONNEES(17,JO) ) * 10000  +
     &         NINT( Z_DONNEES(18,JO) ) * 100
!
        IF ( Z_DONNEES(3,JO).EQ.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(1,JO) ) * 1000  +
     &             NINT( Z_DONNEES(2,JO) )
          WRITE (CLINDIC(3:7),'(I5.5)') IINDIC
        ELSE
          IVALCL = NINT( Z_DONNEES(3,JO) )
          INOCL  = IVALCL / 1000
          ILNCL  = MOD( IVALCL , 1000 )
          IF ( ILNCL.GE.8 ) THEN
            CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
          ELSE
            CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
          ENDIF
        ENDIF
        ZALT = Z_DONNEES(21,JO)
!
        IF ( I_CQ_BDM(19,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(19,JO))
        IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(20,JO))
        IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(21,JO))
        IF ( I_CQ_BDM(14,JO).NE.NABSI .AND. I_CQ_BDM(15,JO).NE.NABSI
     &       .AND. I_CQ_BDM(16,JO).NE.NABSI )
     &    ICQDAT = MAX0( INCQ(I_CQ_BDM(14,JO)) ,
     &                   MAX0( INCQ(I_CQ_BDM(15,JO)) ,
     &                         INCQ(I_CQ_BDM(16,JO)) ) )
        IF ( I_CQ_BDM(17,JO).NE.NABSI .AND. I_CQ_BDM(18,JO).NE.NABSI )
     &    ICQETM = MAX0(INCQ(I_CQ_BDM(17,JO)),INCQ(I_CQ_BDM(18,JO)))
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT
!
        IF ( Z_DONNEES(7,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit     5     niveau significatif en vent
!     bit     6     niveau significatif en temperature
!     bit     7     niveau de vent maximal
!     bit     8     niveau tropopause
!     bit     9     niveau standard
!     bit    10     niveau de surface
!     bit    11     information sur niveau manquante
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres
!     bits 14 et 15 = 0 si partie A
!                   = 1 si partie B
!                   = 2 si partie C
!                   = 3 si partie D

        INBNIV = INT( Z_DONNEES(22,JO) )
        IF ( INBNIV.EQ.0 .OR. INBNIV.EQ.NABSI ) CYCLE OBS_BCLE

        INBP = 0

        PAR_BCLE: DO JN=1,INBNIV
          ID    = 22 + (JN-1)*5
          ICQCV = 3
          ICQPA = 3
          IPART = 0

          IF ( Z_DONNEES(ID+1,JO).NE.RABSI .AND.
     &         I_CQ_BDM(ID+1,JO).NE.2            ) THEN
            ZPNIV  = Z_DONNEES(ID+1,JO)
            IPOCV  = 12
            ZLIM   = 10000.
            ZPTEST = ZPNIV
            IF ( I_CQ_BDM(ID+1,JO).NE.NABSI ) ICQCV = I_CQ_BDM(ID+1,JO)
          ELSE IF ( Z_DONNEES(ID+3,JO).NE.RABSI .AND.
     &              I_CQ_BDM(ID+3,JO).NE.2            ) THEN
            ZPNIV  = Z_DONNEES(ID+3,JO)
            IPOCV  = 13
            ZLIM   = - 16179.7
            ZPTEST = - ZPNIV
            IF ( I_CQ_BDM(ID+3,JO).NE.NABSI ) ICQCV = I_CQ_BDM(ID+3,JO)
          ELSE
            CYCLE PAR_BCLE
          ENDIF

          ICQNV = INT(Z_DONNEES(ID+2,JO))
          INSTD = KBITLU(ICQNV,6,1)
          ISURF = KBITLU(ICQNV,7,1)
          IF ( ZPTEST.GE.ZLIM ) THEN
            IF ( INSTD.EQ.1 ) THEN
              IPART = 0
            ELSE
              IPART = 1
            ENDIF
          ELSE
            IF ( INSTD.EQ.1 ) THEN
              IPART = 2
            ELSE
              IPART = 3
            ENDIF
          ENDIF

!  direction et force du vent

          IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.
     &         Z_DONNEES(ID+5,JO).NE.RABSI .AND.
     &         Z_DONNEES(ID+4,JO).NE.400.   .AND.
     &         I_CQ_BDM(ID+4,JO).NE.2       .AND.
     &         I_CQ_BDM(ID+5,JO).NE.2             ) THEN
            INBP = INBP + 1
            IF ( ISURF.EQ.1 ) THEN
              IVNM(INBP) = NVNUMB(56)
            ELSE
              IVNM(INBP) = NVNUMB(1)
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZPRL(INBP) = Z_DONNEES(ID+5,JO)
            ZVAR(INBP) = Z_DONNEES(ID+4,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQNV, 5)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,IPOCV)
            IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF
!
        ENDDO PAR_BCLE
!
        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

      RETURN
      END
# 1 "ext_satem.f"
      SUBROUTINE EXT_SATEM(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_satem.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_satem.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_satem.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_satem.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_satem.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_satem.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_satem.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_satem.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_satem.f"
C
      PARAMETER ( JP_NBX_PAR = 30  )
C
      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10
C
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(120,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(120,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER CLINDIC*12,CLPROVI(JPXSTPRD+1)*5
      CHARACTER CLPRP(JPXSTPRD+2)*5,CLPRS*5
      CHARACTER CLSAT(JPXSTSAT,JPXSTPRD+1)*3,CLSATF*3
      CHARACTER CLPROD(JPXSTSAT,JPXSTPRD+1)*3
      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER   INCQ(0:3),INBSAT(JPXSTSAT,JPXSTPRD+1)
      INTEGER   IPTOP(JPXSTPRD+1),IPTOS(JPXSTSAT)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 41 "ext_satem.f"

      KNBMECR = 0
      KPLEIN  = 0
C
      DO JM=1,KNBMESS
         ICODM(JM) = 0
      ENDDO
C
      DO J=1,JPXSTSAT
         IPTOS(J) = 0
         DO JJ=1,JPXSTPRD+1
            IPTOP(JJ)    = 0
            INBSAT(J,JJ) = 0
            CLSAT(J,JJ)  = '   '
            CLPROD(J,JJ) = '   '
         ENDDO
      ENDDO
C
      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
      INOSAT  = 0
      ICQUN   = 1
C
C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
         DO J1=1,120
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 400
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
         DO 208 JO=1,I_NB_MESS
C
C  recherche pour suppression des parties C des messages SATEM (temporaire)
C
         IF ( Z_DONNEES(17,JO).LE.1000. ) ICODM(JO) = 1
         IF ( ICODM(JO).EQ.1 ) GOTO 208
C
         ICODM(JO) = 1
         IRLN      = NABSO
         IOTP      = NABSO
         IOCH      = NABSO
         ZLAT      = RABSO
         ZLON      = RABSO
         IDAT      = NABSO
         IETM      = NABSO
         ZALT      = RABSO
         INLV      = NABSO
         IRFL      = 11111
         ISTD      = 0
         CLINDIC   = 12H '        '
         CLLAT     = 12H
         CLLON     = 12H
         ICQLAT    = 1
         ICQLON    = 1
         ICQDAT    = 1
         ICQETM    = 1
         ICQALT    = 1
C
         DO JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
         ENDDO
C
C  Saisie de la locomotive
C
         IOTP = NSATEM
         ZLAT = Z_DONNEES(15,JO)
         ZLON = Z_DONNEES(16,JO)
         IF ( I_CQ_BDM(15,JO).EQ.2 .OR. I_CQ_BDM(16,JO).EQ.2 ) GOTO 208
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH     = 0
         IZERO    = 0
         ITYPINS  = 0
         INUACOUV = 0
         IMETINV  = 0
         II4      = 0
C
            IF ( Z_DONNEES(2,JO).NE.RABSI ) THEN
               ITYPINS = NINT( Z_DONNEES(2,JO) )
C
                  IF ( ITYPINS.EQ.511 ) THEN
                     ITYPINS = 0
                  ELSE IF ( ITYPINS.EQ.448 ) THEN
                     ITYPINS = 1
                  ELSE IF ( ITYPINS.EQ.384 ) THEN
                     ITYPINS = 2
                  ELSE IF ( ITYPINS.EQ.256 ) THEN
                     ITYPINS = 3
                  ELSE IF ( ITYPINS.EQ.320 ) THEN
                     ITYPINS = 4
                  ELSE IF ( ITYPINS.EQ.128 ) THEN
                     ITYPINS = 5
                  ELSE IF ( ITYPINS.EQ.192 ) THEN
                     ITYPINS = 6
                  ELSE IF ( ITYPINS.EQ.64 ) THEN
                     ITYPINS = 7
                  ENDIF
C
            ENDIF
C
            IF ( Z_DONNEES(3,JO).NE.RABSI ) THEN
               IMETHOD  = NINT( Z_DONNEES(3,JO) )
               IMETINV1 = IBITS(IMETHOD,7,1)
               IMETINV2 = IBITS(IMETHOD,6,1)
               ICLAIR   = IBITS(IMETHOD,5,1)
               IMICLAIR = IBITS(IMETHOD,4,1)
               INUAGEUX = IBITS(IMETHOD,3,1)
C
                  IF ( IMETINV1.EQ.1 ) THEN
                     IMETINV = 0
                  ELSE IF ( IMETINV2.EQ.1 ) THEN
                     IMETINV = 1
                  ENDIF
C
                  IF ( ICLAIR.EQ.1 ) THEN
                     INUACOUV = 1
                  ELSE IF ( IMICLAIR.EQ.1 ) THEN
                     INUACOUV = 2
                  ELSE IF ( INUAGEUX.EQ.1 ) THEN
                     INUACOUV = 3
                  ENDIF
C
               II4 = (1-IMETINV)*3 + INUACOUV
            ENDIF
C
         CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,IZERO,
     S                     ITYPINS,INUACOUV,IMETINV,ZLAT,IOCH)
C
         ITERMER = 3
         IF (Z_DONNEES(20,JO).NE.RABSI) ITERMER = NINT(Z_DONNEES(20,JO))
         IOCH    = IOCH + ITERMER*100000000
C
         IDAT = NINT( Z_DONNEES(10,JO) ) * 10000  +
     S          NINT( Z_DONNEES(11,JO) ) * 100    +
     S          NINT( Z_DONNEES(12,JO) )
         IETM = NINT( Z_DONNEES(13,JO) ) * 10000  +
     S          NINT( Z_DONNEES(14,JO) ) * 100
C
            IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
               IINDIC = NINT( Z_DONNEES(1,JO) )
               IOLD   = 0
               IF ( IINDIC.EQ.037 .OR. IINDIC.EQ.038 .OR.
     S              IINDIC.EQ.236 .OR. IINDIC.EQ.238      ) THEN
                  IOLD = 1
                  ISATNO = MOD( NINT( Z_DONNEES(1,JO) ) , 100 )
                  ISATPR = NINT( Z_DONNEES(1,JO) ) / 100
                  IF ( ISATNO.EQ.36 ) THEN
                     INSAT = 203
                  ELSE IF ( ISATNO.EQ.37 ) THEN
                     INSAT = 204
                  ELSE IF ( ISATNO.EQ.38 ) THEN
                     INSAT = 205
                  ELSE
                     GOTO 208
                  ENDIF
                  IF ( ISATPR.EQ.0 ) THEN
                     INPRO = 211
                  ELSE IF ( ISATPR.EQ.2 ) THEN
                     INPRO = 7
                  ELSE
                     GOTO 208
                  ENDIF
               ELSE
                  IOLD  = 0
                  INSAT = IINDIC
                  IF ( Z_DONNEES(95,JO).NE.RABSI ) THEN
                     INPRO = NINT( Z_DONNEES(95,JO) )
                  ELSE
                     INPRO = 7
                  ENDIF
               ENDIF
               ILVESAT = 0
               DO JST=1,NBSTSAT
                  IF ( INSAT.EQ.MSTSATID(JST) ) ILVESAT = JST
               ENDDO
               IF ( ILVESAT.EQ.0 ) GOTO 208
               ILVEPRD = 0
               IF ( INPRO.EQ.211 .OR. INPRO.EQ.7 ) THEN
                  DO JST=1,NBSTPRD
                     IF ( INPRO.EQ.MSTPRDID(JST) ) ILVEPRD = JST
                  ENDDO
                  IF ( ILVEPRD.EQ.0 ) GOTO 208
               ELSE IF ( IOLD.EQ.0 .AND. INPRO.EQ.0 ) THEN
                  ILVEPRD = JPXSTPRD + 1
               ENDIF
C
C  conversion nouveaux/anciens identifiants
C
               IF ( INPRO.EQ.211 ) THEN
                  IF (INSAT.EQ.204 ) THEN
                     IOIND = 037
                  ELSE IF ( INSAT.EQ.205 ) THEN
                     IOIND = 038
                  ENDIF
               ELSE IF ( INSAT.EQ.205 ) THEN
                  IOIND = 239
               ELSE IF ( INSAT.EQ.203 ) THEN
                  IOIND = 236
               ENDIF
               WRITE (CLINDIC(8:10),'(I3.3)') IOIND
            ELSE
               GOTO 208
            ENDIF
C
         IF ( I_CQ_BDM(15,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(15,JO))
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(16,JO))
         IF ( I_CQ_BDM(10,JO).NE.NABSI .AND. I_CQ_BDM(11,JO).NE.NABSI
     S        .AND. I_CQ_BDM(12,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(10,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM(11,JO)) ,
     S                           INCQ(I_CQ_BDM(12,JO)) ) )
         IF ( I_CQ_BDM(13,JO).NE.NABSI .AND. I_CQ_BDM(14,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(13,JO)),INCQ(I_CQ_BDM(14,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(8,JO).NE.RABSI )
     S      ISTD = INT(Z_DONNEES(8,JO)+REPSILON)
C
            IF ( Z_DONNEES(4,JO).NE.RABSI ) THEN
C
               IF ( ISTD.NE.NABSI ) THEN
                  ISTD = ISTD + INT(Z_DONNEES(4,JO)+REPSILON)*1000
               ELSE
                  ISTD = INT(Z_DONNEES(4,JO)+REPSILON) * 1000
               ENDIF
C
            ENDIF

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         INBP = 0
C
C  profil de temperatures virtuelles
C
            DO 203 JTV=1,14
            ID = 23 + (JTV-1)*4
            ICQCV = 3
            IF ( I_CQ_BDM(ID+2,JO).NE.NABSI ) ICQCV = I_CQ_BDM(ID+2,JO)
C
               IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.
     S              I_CQ_BDM(ID+1,JO).NE.2       .AND.
     S              I_CQ_BDM(ID+2,JO).NE.2       .AND.
     S              I_CQ_BDM(ID+4,JO).NE.2             ) THEN
                  INBP = INBP + 1
                  IVNM(INBP) = NVNUMB(67)
                  ZPOB(INBP) = Z_DONNEES(ID+2,JO)
                  ZPRL(INBP) = Z_DONNEES(ID+1,JO)
                  ZVAR(INBP) = Z_DONNEES(ID+4,JO)
                  ICQPA      = 3
                  IF ( I_CQ_BDM(ID+4,JO).NE.NABSI )
     &              ICQPA = I_CQ_BDM(ID+4,JO)
                  IFLG(INBP) = 0
                  IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
                  IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
                  IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
               ENDIF
C
 203        CONTINUE
C
C  profil de contenus en eau precipitable
C
            DO 204 JQEP=1,3
            ID = 79 + (JQEP-1)*4
C
               IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.
     S              I_CQ_BDM(ID+1,JO).NE.2       .AND.
     S              I_CQ_BDM(ID+2,JO).NE.2       .AND.
     S              I_CQ_BDM(ID+4,JO).NE.2             ) THEN
                  INBP = INBP + 1
                  IVNM(INBP) = NVNUMB(6)
                  ZPOB(INBP) = Z_DONNEES(ID+2,JO)
                  ZPRL(INBP) = Z_DONNEES(ID+1,JO)
                  ZVAR(INBP) = Z_DONNEES(ID+4,JO)
                  ICQPA      = 3
                  IF ( I_CQ_BDM(ID+4,JO).NE.NABSI )
     &              ICQPA = I_CQ_BDM(ID+4,JO)
                  IFLG(INBP) = 0
                  IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
                  IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
                  IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
               ENDIF
C
 204        CONTINUE
C
C  Temporairement les parties C des messages SATEM ne sont pas retenues
C  --------------------------------------------------------------------
C
      ILSAUTE = 1
      IF ( ILSAUTE.EQ.1 ) GOTO 207
C
C  Saisie de l'eventuelle partie C du meme message SATEM
C
         JOD = JO + 1
C
            DO 206 JOS=JOD,I_NB_MESS
            IF ( ICODM(JOS).EQ.1 ) GOTO 206
            ZLATB = Z_DONNEES(15,JOS)
            ZLONB = Z_DONNEES(16,JOS)
            IF ( Z_DONNEES(1,JOS).NE.RABSI )
     S         IINDICB = NINT( Z_DONNEES(1,JOS) )
C
               IF ( ZLATB.EQ.ZLAT .AND. ZLONB.EQ.ZLON .AND.
     S              IINDICB.EQ.IINDIC                       ) THEN
C
C  complement du profil de temperatures virtuelles
C
                     DO 205 JTV=1,3
                     ID = 23 + (JTV-1)*4
C
                        IF ( Z_DONNEES(ID+4,JOS).NE.RABSI .AND.
     S                       I_CQ_BDM(ID+1,JOS).NE.2       .AND.
     S                       I_CQ_BDM(ID+2,JOS).NE.2       .AND.
     S                       I_CQ_BDM(ID+4,JOS).NE.2             ) THEN
                           INBP = INBP + 1
                           IVNM(INBP) = NVNUMB(67)
                           ZPOB(INBP) = Z_DONNEES(ID+2,JOS)
                           ZPRL(INBP) = Z_DONNEES(ID+1,JOS)
                           ZVAR(INBP) = Z_DONNEES(ID+4,JOS)
                           ICQPA      = 3
                           IF ( I_CQ_BDM(ID+4,JO).NE.NABSI )
     &                     ICQPA = I_CQ_BDM(ID+4,JO)
                           IFLG(INBP) = 0
                           IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
                           IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
                           IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
                        ENDIF
C
 205                 CONTINUE
C
                  ICODM(JOS) = 1
                  GOTO 206
               ENDIF
C
 206        CONTINUE
C
 207     INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               INBSAT(ILVESAT,ILVEPRD) = INBSAT(ILVESAT,ILVEPRD) + 1
               WRITE (CLSAT(ILVESAT,ILVEPRD)(1:3),'(I3.3)') INSAT
               WRITE (CLPROD(ILVESAT,ILVEPRD)(1:3),'(I3.3)') INPRO
               IPTOP(ILVEPRD) = IPTOP(ILVEPRD) + 1
               IPTOS(ILVESAT) = IPTOS(ILVESAT) + 1
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + 1
            ENDIF
C
 208     CONTINUE
C
C-----------------------------------------------------------------------
C
C  Impressions
C  -----------
C
 300  CONTINUE
C
      ITOT = 0
      DO J=1,JPXSTSAT
         DO JJ=1,JPXSTPRD+1
            IPTOP(JJ) = 0
            CLPRP(JJ) = '     '
            ITOT      = ITOT + INBSAT(J,JJ)
         ENDDO
      ENDDO
C
      IF ( ITOT.GT.0 ) THEN
         WRITE (NULOUT,301)
         DO J=1,JPXSTSAT
            CLSATF = '   '
            CLPRS  = '     '
            ITOTP  = 0
            DO JJ=1,JPXSTPRD+1
               CLPROVI(JJ) = '     '
               IF ( INBSAT(J,JJ).GT.0 ) THEN
                  ITOTP  = ITOTP + INBSAT(J,JJ)
                  CLSATF = CLSAT(J,JJ)
                  WRITE (CLPROVI(JJ),'(I5)') INBSAT(J,JJ)
                  WRITE (CLPRS,'(I5)') ITOTP
                  IPTOP(JJ) = IPTOP(JJ) + INBSAT(J,JJ)
               ENDIF
            ENDDO
            IF ( ITOTP.GT.0 ) WRITE (NULOUT,302)
     S         CLSATF,(CLPROVI(JJ),JJ=1,JPXSTPRD+1),CLPRS
         ENDDO
         DO J=1,JPXSTPRD+1
            IF ( IPTOP(J).GT.0 ) WRITE (CLPRP(J),'(I5)') IPTOP(J)
         ENDDO
         WRITE (CLPRP(JPXSTPRD+2),'(I5)') ITOT
         WRITE (NULOUT,303) CLPRP
      ENDIF
C
 301  FORMAT(/,4X,' Extraction des messages SATEM ',/,5X,29('-'),//,
     S       28X,'------- producteurs ------- ',/,'    num. satel',
     S       'lite      Lannion        Nesdis        autre       ',
     s       '      Totaux ',/)
 302  FORMAT(10X,A3,12X,A5,9X,A5,9X,A5,13X,A5)
 303  FORMAT(/,8X,'Totaux',11X,A5,9X,A5,9X,A5,13X,A5,///)
C
C-----------------------------------------------------------------------
C
 400  RETURN
      END
# 1 "ext_satgeo.f"
      SUBROUTINE EXT_SATGEO(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_satgeo.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_satgeo.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_satgeo.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_satgeo.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_satgeo.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_satgeo.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_satgeo.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_satgeo.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_satgeo.f"
C
      PARAMETER ( JP_NBX_PAR = 3      )
C
      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10
C
      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS            *   20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE             *   14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)       *   15
      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(5,KNBMESS)   *   80
      CHARACTER  CL_FROM          * 127 , CL_ORDER                *  127
      CHARACTER  CL_BASE          *   1 , CL_WHERE                * 1023
      CHARACTER  CL_AUTORISATION  *  30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(30,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(30,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER  CLINDIC*12,CLSAT(3)*12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      INTEGER    INBMSB(3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 39 "ext_satgeo.f"

      KNBMECR = 0
      KPLEIN  = 0
C
      DO J=1,127
         CL_FROM(J:J)  = ' '
         CL_ORDER(J:J) = ' '
      ENDDO
C
      DO J=1,1023
         CL_WHERE(J:J)  = ' '
      ENDDO
C
      DO J=1,3
         CLSAT(J)  = '            '
         INBMSB(J) = 0
      ENDDO
C
      CLSAT(1) = ' Meteosat-5 '
      CLSAT(2) = ' Meteosat-7 '
      CLSAT(3) = ' autre      '
C
      INCQ(0)  = 0
      INCQ(1)  = 2
      INCQ(2)  = 3
      INCQ(3)  = 1
C
      ICQUN    = 1

C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
      CL_BASE(1:1)        = 'Y'
      CL_WHERE( 1:19)     = ' and dd is not null'
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE
C
      DO J2=1,KNBMESS
         CL_DONNEES(1,J2) = '                              '//
     S    '                                                     '
         CL_DONNEES(2,J2) = '                              '//
     S    '                                                     '
         CL_DONNEES(3,J2) = '                              '//
     S    '                                                     '
         CL_DONNEES(4,J2) = '                              '//
     S    '                                                     '
         CL_DONNEES(5,J2) = '                              '//
     S    '                                                     '
         DO J1=1,30
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMCLAUSE( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                     CL_MAX_DATE , CL_AUTORISATION ,
     S                     CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                     CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                     CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                     I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                     DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                     I_NBRE_STAT , CL_FROM , CL_WHERE ,
     S                     CL_ORDER , CL_BASE , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 400
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
      DO 201 JO=1,I_NB_MESS
         IF ( Z_DONNEES(16,JO).EQ.RABSI .OR.
     S        I_CQ_BDM(16,JO).EQ.2            ) GOTO 201
         IRLN    = NABSO
         IOTP    = NABSO
         IOCH    = NABSO
         ZLAT    = RABSO
         ZLON    = RABSO
         IDAT    = NABSO
         IETM    = NABSO
         ZALT    = RABSO
         INLV    = NABSO
         IRFL    = 11111
         ISTD    = 0
         CLINDIC = 12H '        '
         CLLAT   = 12H
         CLLON   = 12H
         ICQLAT  = 1
         ICQLON  = 1
         ICQDAT  = 1
         ICQETM  = 1
         ICQALT  = 1
C
         DO JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
         ENDDO
C
C  Saisie de la locomotive
C
         IOTP = NSATOB
         ZLAT = Z_DONNEES(12,JO)
         ZLON = Z_DONNEES(13,JO)
         IF ( I_CQ_BDM(12,JO).EQ.2 .OR. I_CQ_BDM(13,JO).EQ.2 ) GOTO 201
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         IMETMES = 0
         INOSAT  = 69
C
C   methode de mesure des vents
C  -----------------------------
C
C   1 vents derives du deplacement des nuages dans le canal infra-rouge
C   2 vents derives du deplacement des nuages dans le canal visible
C   3 vents derives des mouvements des nuages dans le canal vapeur d'eau
C   4 vents derives des mouvements des nuages dans les canaux spectraux combines
C
         IF ( Z_DONNEES(14,JO).NE.RABSI )
     S      IMETMES = NINT( Z_DONNEES(14,JO) )
         IF ( IMETMES.EQ.15 ) IMETMES = 0
C
C   origine        --------- BDM ---------           CMAFOC
C                 I1I2I2  ->  I6I6I6 F3F3F3        OCH   SID
C  ---------------------------------------------------------------------------
C   Meteosat-5      005         052    254          62   052     Europe
C   Meteosat-7                  054    254          62   054     Europe
C   autre             ?                             69
C
         IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
            WRITE (CLINDIC(8:10),'(I3.3)') NINT( Z_DONNEES(1,JO) )
            INOSAT = NINT( Z_DONNEES(1,JO) ) / 100
            IF ( INOSAT.EQ.0 ) THEN
               INOSAT = 62
               IF ( CLINDIC(9:10).EQ.'05' .OR.
     S              CLINDIC(9:10).EQ.'52'      ) THEN
                  INBMSB(1) = INBMSB(1) + 1
               ELSE IF ( CLINDIC(9:10).EQ.'07' .OR.
     S                   CLINDIC(9:10).EQ.'54'      ) THEN
                  INBMSB(2) = INBMSB(2) + 1
               ENDIF
            ELSE
               INOSAT = 69
               INBMSB(3) = INBMSB(3) + 1
            ENDIF
         ELSE
            GOTO 201
         ENDIF
C
         IZERO = 0
         CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,INOSAT,
     S                     IZERO,IZERO,IMETMES,ZLAT,IOCH)
C
         IDAT = NINT( Z_DONNEES( 7,JO) ) * 10000  +
     S          NINT( Z_DONNEES( 8,JO) ) * 100    +
     S          NINT( Z_DONNEES( 9,JO) )
         IETM = NINT( Z_DONNEES(10,JO) ) * 10000  +
     S          NINT( Z_DONNEES(11,JO) ) * 100
C
         IF ( I_CQ_BDM(12,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(12,JO))
         IF ( I_CQ_BDM(13,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(13,JO))
         IF ( I_CQ_BDM( 7,JO).NE.NABSI .AND. I_CQ_BDM( 8,JO).NE.NABSI
     S        .AND. I_CQ_BDM( 9,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM( 7,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM( 8,JO)) ,
     S                           INCQ(I_CQ_BDM( 9,JO)) ) )
         IF ( I_CQ_BDM(10,JO).NE.NABSI .AND. I_CQ_BDM(11,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(10,JO)),INCQ(I_CQ_BDM(11,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(5,JO).NE.RABSI )
     S      ISTD = INT(Z_DONNEES(5,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         ZPRESS = Z_DONNEES(16,JO)
         ICQCV  = 3
         ICQPAT = 3
         ICQPAV = 3
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQCV  = I_CQ_BDM(16,JO)
         IF ( I_CQ_BDM(17,JO).NE.NABSI ) ICQPAT = I_CQ_BDM(17,JO)
         IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPAV = I_CQ_BDM(18,JO)
         INBP = 0
C
C  temperature
C
         IF ( Z_DONNEES(17,JO).NE.RABSI .AND.
     S        I_CQ_BDM(17,JO).NE.2             ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(8)
            ZPOB(INBP) = ZPRESS
            ZVAR(INBP) = Z_DONNEES(17,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPAT,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
         ENDIF
C
C
C  direction et force du vent
C
         IF ( Z_DONNEES(18,JO).NE.RABSI .AND.
     S        Z_DONNEES(19,JO).NE.RABSI .AND.
     S        Z_DONNEES(18,JO).NE.400.   .AND.
     S        I_CQ_BDM(18,JO).NE.2       .AND.
     S        I_CQ_BDM(19,JO).NE.2             ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(1)
            ZPOB(INBP) = ZPRESS
            ZPRL(INBP) = Z_DONNEES(19,JO)
            ZVAR(INBP) = Z_DONNEES(18,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPAV,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            IFLG(INBP) = ICQPAV*10 + ICQCV
         ENDIF
C
         INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
         IF ( INBP.GT.0 ) THEN
            WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                       IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                       (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                       IFLG(J),J=1,INBP)
            KNBMECR = KNBMECR + 1
            KNBWAG  = KNBWAG + 1
         ENDIF
C
 201  CONTINUE
C
C-----------------------------------------------------------------------
C
C  Impressions
C  -----------
C
 300  CONTINUE
C
      ITOT = 0
      DO J=1,3
         ITOT = ITOT + INBMSB(J)
      ENDDO
C
      IF ( ITOT.GT.0 ) THEN
         WRITE (NULOUT,301)
         DO J=1,3
            IF ( INBMSB(J).GT.0 )  WRITE (NULOUT,302) CLSAT(J),INBMSB(J)
         ENDDO
         WRITE (NULOUT,303)
      ENDIF
C
 301  FORMAT(/,4X,' Extraction des messages SATGEO ',/,5X,30('-'),/)
 302  FORMAT(2X,A12,5X,I5)
 303  FORMAT(//)
C
C-----------------------------------------------------------------------
C
 400  RETURN
      END
# 1 "ext_satob.f"
      SUBROUTINE EXT_SATOB(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 5 "ext_satob.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 6 "ext_satob.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 7 "ext_satob.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 8 "ext_satob.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 9 "ext_satob.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 10 "ext_satob.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 11 "ext_satob.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 12 "ext_satob.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 13 "ext_satob.f"

      PARAMETER ( JP_NBX_PAR = 3      )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS            *   20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE             *   14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)       *   15
      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(5,KNBMESS)   *   80
      CHARACTER  CL_FROM          * 127 , CL_ORDER                *  127
      CHARACTER  CL_BASE          *   1 , CL_WHERE                * 1023
      CHARACTER  CL_AUTORISATION  *  30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(30,KNBMESS) , I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(30,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC*12,CLIDSB*12,CLNOSAT(8)*3
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      INTEGER    INBMSB(8)
      INTEGER    ICMASAT(0:9)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)


# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 40 "ext_satob.f"

      KNBMECR = 0
      KPLEIN  = 0

      DO J=1,127
        CL_FROM(J:J)  = ' '
        CL_ORDER(J:J) = ' '
      ENDDO

      DO J=1,1023
        CL_WHERE(J:J)  = ' '
      ENDDO

      DO J=1,8
        CLNOSAT(J) = '   '
        INBMSB(J)  = 0
      ENDDO

      INBSB    = 0

      ICMASAT(0) = 62
      ICMASAT(1) = 68
      ICMASAT(2) = 60
      ICMASAT(3) = 64
      ICMASAT(4) = 63
      ICMASAT(5) = 69
      ICMASAT(6) = 69
      ICMASAT(7) = 69
      ICMASAT(8) = 69
      ICMASAT(9) = 69

      INCQ(0)  = 0
      INCQ(1)  = 2
      INCQ(2)  = 3
      INCQ(3)  = 1

      ICQUN    = 1

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
      CL_BASE(1:1)        = 'Y'
      CL_WHERE(1:19)      = ' and dd is not null'

      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS

      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE

      DO J2=1,KNBMESS
        CL_DONNEES(1,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(2,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(3,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(4,J2) = '                              '//
     S    '                                                     '
        CL_DONNEES(5,J2) = '                              '//
     S    '                                                     '
        DO J1=1,30
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

      CALL RDLLTDOMCLAUSE( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                     CL_MAX_DATE , CL_AUTORISATION ,
     &                     CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                     CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     &                     CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     &                     I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                     DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     &                     I_NBRE_STAT , CL_FROM , CL_WHERE ,
     &                     CL_ORDER , CL_BASE , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S     I_CODE_RETOUR_EXT.NE.1       ) THEN
        PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      I252  = 0
      I253  = 0
      I254  = 0

      OBS_BCLE: DO JO=1,I_NB_MESS
        IF ( Z_DONNEES(16,JO).EQ.RABSI .OR.
     &       I_CQ_BDM(16,JO).EQ.2            ) CYCLE OBS_BCLE
        IRLN    = NABSO
        IOTP    = NABSO
        IOCH    = NABSO
        ZLAT    = RABSO
        ZLON    = RABSO
        IDAT    = NABSO
        IETM    = NABSO
        ZALT    = RABSO
        INLV    = NABSO
        IRFL    = 11111
        ISTD    = 0
        CLINDIC = 12H '        '
        CLLAT   = 12H
        CLLON   = 12H
        ICQLAT  = 1
        ICQLON  = 1
        ICQDAT  = 1
        ICQETM  = 1
        ICQALT  = 1

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSATOB
        ZLAT = Z_DONNEES(14,JO)
        ZLON = Z_DONNEES(15,JO)
        IF ( I_CQ_BDM(14,JO).EQ.2 .OR. I_CQ_BDM(15,JO).EQ.2 )
     &    CYCLE OBS_BCLE
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH    = 0
        IMETMES = 0
        INOSAT  = 69

!   methode de mesure des vents
!  -----------------------------

!   1 vents derives du deplacement des nuages dans le canal infra-rouge
!   2 vents derives du deplacement des nuages dans le canal visible
!   3 vents derives des mouvements des nuages dans le canal vapeur d'eau
!   4 vents derives des mouvements des nuages dans les canaux spectraux combines

        IF ( Z_DONNEES(2,JO).NE.RABSI ) IMETMES = NINT(Z_DONNEES(2,JO))

!   origine        --------- BDM ---------           CMAFOC
!                 I1I2I2  ->  I6I6I6 F3F3F3        OCH   SID
!  ---------------------------------------------------------------------------
!   Meteosat-5      005         052    254          62   052     Europe
!   Meteosat-6      006         053    254          62   053     Europe
!   Meteosat-7                  054    254          62   054     Europe
!   GMS-5           105         152     34          68   152     Japon
!   GOES-8        221/252       252      7          60   252     Etats-Unis
!   GOES-9        222/253       253      7          60   253     Etats-Unis
!   GOES-10         254         254      7          60   254     Etats-Unis
!   Indsat          420                             63   420     Inde
!   autre             ?                             69

        IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
          WRITE (CLINDIC(8:10),'(I3.3)') NINT( Z_DONNEES(1,JO) )
          IBDMSAT = NINT( Z_DONNEES(1,JO) ) / 100
          IF ( IBDMSAT.GE.0 .AND. IBDMSAT.LE.9 )
     &      INOSAT = ICMASAT(IBDMSAT)
          IF ( INOSAT.EQ.60 ) THEN
            IF ( CLINDIC(9:10).EQ.'52' ) THEN
              I252 = I252 + 1
!             IF ( MOD(I252,4).NE.1 ) CYCLE OBS_BCLE
            ELSE IF ( CLINDIC(9:10).EQ.'53' ) THEN
              I253 = I253 + 1
!             IF ( MOD(I253,4).NE.1 ) CYCLE OBS_BCLE
            ELSE IF ( CLINDIC(9:10).EQ.'54' ) THEN
              I254 = I254 + 1
!             IF ( MOD(I254,4).NE.1 ) CYCLE OBS_BCLE
            ENDIF
          ENDIF
          ILYENA = 0
          DO JSB=1,INBSB
            IF ( CLINDIC(8:10).EQ.CLNOSAT(JSB) ) ILYENA = JSB
          ENDDO
          IF ( ILYENA.EQ.0 ) THEN
            INBSB          = INBSB + 1
            IF ( INBSB.GT.7 ) INBSB = 8
            CLNOSAT(INBSB) = CLINDIC(8:10)
            INBMSB(INBSB)  = INBMSB(INBSB) + 1
          ELSE
            INBMSB(ILYENA) = INBMSB(ILYENA) + 1
          ENDIF
        ELSE
          CYCLE OBS_BCLE
        ENDIF

        IZERO = 0
        CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,INOSAT,
     &                    IZERO,IZERO,IMETMES,ZLAT,IOCH)

        IDAT = NINT( Z_DONNEES( 9,JO) ) * 10000  +
     &         NINT( Z_DONNEES(10,JO) ) * 100    +
     &         NINT( Z_DONNEES(11,JO) )
        IETM = NINT( Z_DONNEES(12,JO) ) * 10000  +
     &         NINT( Z_DONNEES(13,JO) ) * 100

        IF ( I_CQ_BDM(14,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(14,JO))
        IF ( I_CQ_BDM(15,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(15,JO))
        IF ( I_CQ_BDM( 9,JO).NE.NABSI .AND. I_CQ_BDM(10,JO).NE.NABSI
     &       .AND. I_CQ_BDM(11,JO).NE.NABSI )
     &    ICQDAT = MAX0( INCQ(I_CQ_BDM( 9,JO)) ,
     &                   MAX0( INCQ(I_CQ_BDM(10,JO)) ,
     &                         INCQ(I_CQ_BDM(11,JO)) ) )
        IF ( I_CQ_BDM(12,JO).NE.NABSI .AND. I_CQ_BDM(13,JO).NE.NABSI )
     &     ICQETM = MAX0(INCQ(I_CQ_BDM(12,JO)),INCQ(I_CQ_BDM(13,JO)))
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT

        IF ( Z_DONNEES(7,JO).NE.RABSI )
     &     ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

        IF ( Z_DONNEES(3,JO).NE.RABSI ) THEN
          IF ( ISTD.NE.NABSI ) THEN
            ISTD = ISTD + INT(Z_DONNEES(3,JO)+REPSILON)*1000
          ELSE
            ISTD = INT(Z_DONNEES(3,JO)+REPSILON) * 1000
          ENDIF
        ENDIF

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres

        ZPRESS = Z_DONNEES(16,JO)
        ICQCV = 3
        ICQPA = 3
        IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQCV = I_CQ_BDM(16,JO)
        IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPA = I_CQ_BDM(18,JO)
        INBP = 0

!  direction et force du vent

        IF ( Z_DONNEES(18,JO).NE.RABSI .AND.
     &       Z_DONNEES(19,JO).NE.RABSI .AND.
     &       Z_DONNEES(18,JO).NE.400.  .AND.
     &       I_CQ_BDM(18,JO).NE.2      .AND.
     &       I_CQ_BDM(19,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(1)
          ZPOB(INBP) = ZPRESS
          ZPRL(INBP) = Z_DONNEES(19,JO)
          ZVAR(INBP) = Z_DONNEES(18,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

!  Impressions
!  -----------

      ITOT = 0
      DO J=1,8
        ITOT = ITOT + INBMSB(J)
      ENDDO

      IF ( ITOT.GT.0 ) THEN
        WRITE (NULOUT,301)
        DO J=1,8
          IF ( CLNOSAT(J).EQ.'052' ) THEN
            CLIDSB = ' Meteosat-5 '
          ELSE IF ( CLNOSAT(J).EQ.'053' ) THEN
            CLIDSB = ' Meteosat-6 '
          ELSE IF ( CLNOSAT(J).EQ.'054' ) THEN
            CLIDSB = ' Meteosat-7 '
          ELSE IF ( CLNOSAT(J).EQ.'252' ) THEN
            CLIDSB = ' GOES-8     '
          ELSE IF ( CLNOSAT(J).EQ.'253' ) THEN
            CLIDSB = ' GOES-9     '
          ELSE IF ( CLNOSAT(J).EQ.'254' ) THEN
            CLIDSB = ' GOES-10    '
          ELSE IF ( CLNOSAT(J).EQ.'152' ) THEN
            CLIDSB = ' GMS-5      '
          ELSE IF ( CLNOSAT(J).EQ.'420' ) THEN
            CLIDSB = ' Indsat     '
          ELSE
            CLIDSB = ' autre      '
          ENDIF
          IF ( INBMSB(J).GT.0 )
     &      WRITE (NULOUT,302) CLIDSB,CLNOSAT(J),INBMSB(J)
        ENDDO
        WRITE (NULOUT,303)
      ENDIF

 301  FORMAT(/,4X,' Extraction des messages SATOB ',/,5X,29('-'),/)
 302  FORMAT(2X,A12,2X,A3,5X,I5)
 303  FORMAT(//)

!-----------------------------------------------------------------------

      RETURN
      END
# 1 "ext_synop.f"
      SUBROUTINE EXT_SYNOP(KNBMESS,KNBMECR,CDTYPM,KNBWAG,KAUSTRA,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)


# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 7 "ext_synop.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 8 "ext_synop.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 9 "ext_synop.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 10 "ext_synop.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 11 "ext_synop.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 12 "ext_synop.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 13 "ext_synop.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 14 "ext_synop.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 15 "ext_synop.f"

      PARAMETER ( JP_NBX_PAR = 15     )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     *  20 , CL_VERS_MESS            *   20
      CHARACTER  CL_MIN_DATE      *  14 , CL_MAX_DATE             *   14
      CHARACTER  CL_LAST_ARRIVED  *   1 , CL_LISTE_PARAM(1)       *   15
      CHARACTER  CL_LISTE_STAT(1) *   4 , CL_DONNEES(5,KNBMESS)   *   80
      CHARACTER  CL_AUTORISATION  *  30
      CHARACTER  CL_FROM          * 127 , CL_ORDER                *  127
      CHARACTER  CL_BASE          *   1 , CL_WHERE                * 1023
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(150,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(150,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)


# 1 "yomfthermo.h"
C-----------------------------------------------------------------------
C  CD YOMFTHERMO : comdeck contenant les functions ilnine des fonctions
C  -------------   thermodynamiques
C  Auteur        : Ph. Caille                                  11/97
C-----------------------------------------------------------------------
C  fonctions thermodynamiques absolues
C  -----------------------------------
C  RLV : chaleur latente de vaporisation
C  RLS : chaleur latente de sublimation
C  RLF : chaleur latente de fusion
C  ESW : saturation en presence d'eau
C  ESS : saturation en presence de glace
C  ES  : saturation (si T > RTT eau, si T < RTT glace)
C
C  PTARG : temperature
C
      RLV(PTARG) = RLVTT + ( RCPV - RCW ) * ( PTARG - RTT )
      RLS(PTARG) = RLSTT + ( RCPV - RCS ) * ( PTARG - RTT )
      RLF(PTARG) = RLS(PTARG) - RLV(PTARG)
      ESW(PTARG) = EXP( RALPW - RBETW/PTARG - RGAMW*LOG(PTARG) )
      ESS(PTARG) = EXP( RALPS - RBETS/PTARG - RGAMS*LOG(PTARG) )
      ES (PTARG) = EXP(
     S           (RALPW+RALPD*MAX(0.,SIGN(1.,RTT-PTARG)))
     S          -(RBETW+RBETD*MAX(0.,SIGN(1.,RTT-PTARG)))/PTARG
     S          -(RGAMW+RGAMD*MAX(0.,SIGN(1.,RTT-PTARG)))*LOG(PTARG))
C-----------------------------------------------------------------------
C  fonctions thermodynamiques definies de la physique
C
C  Tension de vapeur saturante
C  ---------------------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FOEW ( PTARG,PDELARG ) = EXP (
     S     ( RALPW+PDELARG*RALPD )
     S   - ( RBETW+PDELARG*RBETD ) / PTARG
     S   - ( RGAMW+PDELARG*RGAMD ) * LOG(PTARG) )
C
C  fonction derive du logarithme neperien de la precedente
C  -------------------------------------------------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FODLEW ( PTARG,PDELARG ) = (
     S       ( RBETW+PDELARG*RBETD )
     S     - ( RGAMW+PDELARG*RGAMD ) * PTARG )
     S     / ( PTARG*PTARG )
C
C  Humidite specifique saturante
C  -----------------------------
C  PESPFAR : rapport FOEW sur pression
C
      FOQS ( PESPFAR ) = PESPFAR / ( 1.+RETV*MAX(0.,(1.-PESPFAR)) )
C
C  fonction derivee en temperature de la precedente (FOQS)
C  -------------------------------------------------------
C  PQSFARG : FOQS
C  PESPFAR : rapport FOEW sur pression
C  PDLEFAR : FODLEW
C
      FODQS ( PQSFARG,PESPFAR,PDLEFAR ) = ( PQSFARG
     *    * (1.-PQSFARG)*PDLEFAR ) / (1.-PESPFAR)
C
C  Chaleur latente
C  ---------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FOLH ( PTARG,PDELARG ) =  RV * (
     *     ( RBETW+PDELARG*RBETD )
     *   - ( RGAMW+PDELARG*RGAMD ) * PTARG )
C-----------------------------------------------------------------------
# 40 "ext_synop.f"

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 41 "ext_synop.f"

      EW(T) = EXP( 60.22274788372                                    -
     S             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -
     S             ( 6822.400210096 -
     S               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -
     S             ALOG(T)*( 5.139266694451 -
     S               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )

      KNBMECR = 0
      KPLEIN  = 0

      ZALTSY  = 500.

      DO J=1,127
        CL_FROM(J:J)  = ' '
        CL_ORDER(J:J) = ' '
      ENDDO

      DO J=1,1023
        CL_WHERE(J:J) = ' '
      ENDDO

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '

      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      IF ( KAUSTRA.EQ.1 ) THEN
        PRINT *,' '
        PRINT *,' Extraction des SYNOP australiens '
        PRINT *,' '

        CL_MIN_DATE     = CDATDEB(3)
        CL_MAX_DATE     = CDATFIN(3)
        CL_BASE(1:1)    = 'Y'
        CL_WHERE( 1:27) = " and lltbufr_val >= '93000'"
        CL_WHERE(28:54) = " and lltbufr_val <= '95999'"

        DL_MIN_LAT      = -60.
        DL_MAX_LAT      = -10.
        DL_MIN_LON      = 110.
        DL_MAX_LON      = 180.

        DO J2=1,KNBMESS
          CL_DONNEES(1,J2) = '                              '//
     &      '                                                     '
          CL_DONNEES(2,J2) = '                              '//
     &      '                                                     '
          CL_DONNEES(3,J2) = '                              '//
     &      '                                                     '
          CL_DONNEES(4,J2) = '                              '//
     &      '                                                     '
          CL_DONNEES(5,J2) = '                              '//
     &      '                                                     '
          DO J1=1,150
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
          ENDDO
        ENDDO

        CALL RDLLTDOMCLAUSE( CL_TYPE_MESS , CL_VERS_MESS ,
     &    CL_MIN_DATE , CL_MAX_DATE , CL_AUTORISATION ,
     &    CL_LAST_ARRIVED , I_PAS_DE_TPS , CL_LISTE_PARAM ,
     &    I_NB_PARAM , Z_DONNEES , CL_DONNEES , I_CQ_BDM ,
     &    I_TYPE_SORTIE , I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &    DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT , I_NBRE_STAT ,
     &    CL_FROM , CL_WHERE , CL_ORDER , CL_BASE , I_CODE_RETOUR_EXT )

      ELSE

        PRINT *,' '
        PRINT *,' Extraction des ',CDTYPM
        PRINT *,' '

        CL_MIN_DATE = CDATDEB(1)
        CL_MAX_DATE = CDATFIN(1)

        DL_MIN_LAT  = PLATS
        DL_MAX_LAT  = PLATN
        DL_MIN_LON  = PLONO
        DL_MAX_LON  = PLONE

        DO J2=1,KNBMESS
          CL_DONNEES(1,J2) = '                              '//
     &      '                                                     '
          CL_DONNEES(2,J2) = '                              '//
     &     '                                                     '
          CL_DONNEES(3,J2) = '                              '//
     &      '                                                     '
          CL_DONNEES(4,J2) = '                              '//
     &      '                                                     '
          CL_DONNEES(5,J2) = '                              '//
     &      '                                                     '
          DO J1=1,150
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
          ENDDO
        ENDDO

       CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS ,
     &    CL_MIN_DATE , CL_MAX_DATE , CL_AUTORISATION ,
     &    CL_LAST_ARRIVED , I_PAS_DE_TPS , CL_LISTE_PARAM ,
     &    I_NB_PARAM , Z_DONNEES , CL_DONNEES , I_CQ_BDM ,
     &    I_TYPE_SORTIE , I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &    DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT , I_NBRE_STAT ,
     &    I_CODE_RETOUR_EXT )
      ENDIF

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
&
      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     &     I_CODE_RETOUR_EXT.NE.1       ) THEN
        PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &         ' I_CODE_RETOUR_EXT = ',I8,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      OBS_BCLE: DO JO=1,I_NB_MESS
        IRLN    = NABSO
        IOTP    = NABSO
        IOCH    = NABSO
        ZLAT    = RABSO
        ZLON    = RABSO
        IDAT    = NABSO
        IETM    = NABSO
        ZALT    = RABSO
        INLV    = NABSO
        IRFL    = 11111
        ISTD    = 0
        CLINDIC = 12H '        '
        CLLAT   = 12H
        CLLON   = 12H
        ICQLAT  = 1
        ICQLON  = 1
        ICQDAT  = 1
        ICQETM  = 1
        ICQALT  = 1

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSYNOP
        ZLAT = Z_DONNEES(18,JO)
        ZLON = Z_DONNEES(19,JO)
        IF ( I_CQ_BDM(18,JO).EQ.2 .OR. I_CQ_BDM(19,JO).EQ.2 )
     &    CYCLE OBS_BCLE
        IOCH    = 0
        ITYPSTA = 3
        IZERO   = 0
        IF (Z_DONNEES(12,JO).NE.RABSI) ITYPSTA = NINT(Z_DONNEES(12,JO))
        CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPSTA,IZERO,IZERO,IZERO,
     &                    IZERO,IZERO,IZERO,ZLAT,IOCH)
        IITY = MOD( IOCH , 1000 )
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IDAT = NINT( Z_DONNEES(13,JO) ) * 10000  +
     &         NINT( Z_DONNEES(14,JO) ) * 100    +
     &         NINT( Z_DONNEES(15,JO) )
        IETM = NINT( Z_DONNEES(16,JO) ) * 10000  +
     &         NINT( Z_DONNEES(17,JO) ) * 100

        IF ( Z_DONNEES(3,JO).EQ.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(1,JO) ) * 1000  +
     &             NINT( Z_DONNEES(2,JO) )
          WRITE (CLINDIC(3:7),'(I5.5)') IINDIC
        ELSE
          IVALCL = NINT( Z_DONNEES(3,JO) )
          INOCL  = IVALCL / 1000
          ILNCL  = MOD( IVALCL , 1000 )
          IF ( ILNCL.GE.8 ) THEN
            CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
          ELSE
            CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
          ENDIF
        ENDIF

        IF ( Z_DONNEES(20,JO).NE.RABSI ) ZALT = Z_DONNEES(20,JO)

        IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(18,JO))
        IF ( I_CQ_BDM(19,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(19,JO))
        IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(20,JO))
        IF ( I_CQ_BDM(13,JO).NE.NABSI .AND. I_CQ_BDM(14,JO).NE.NABSI
     &       .AND. I_CQ_BDM(15,JO).NE.NABSI )
     &    ICQDAT = MAX0( INCQ(I_CQ_BDM(13,JO)) ,
     &             MAX0( INCQ(I_CQ_BDM(14,JO)) ,
     &                   INCQ(I_CQ_BDM(15,JO)) ) )
        IF ( I_CQ_BDM(16,JO).NE.NABSI .AND. I_CQ_BDM(17,JO).NE.NABSI )
     &    ICQETM = MAX0(INCQ(I_CQ_BDM(16,JO)),INCQ(I_CQ_BDM(17,JO)))
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT

        IF ( Z_DONNEES(7,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

        ZPSTA = RABSO
        ZPMER = RABSO
        ICQCV = 3

        IF ( Z_DONNEES(24,JO).NE.RABSI .AND. I_CQ_BDM(24,JO).NE.2 )
     &    ZPMER = Z_DONNEES(24,JO)

        IF ( Z_DONNEES(21,JO).NE.RABSI .AND.
     &       I_CQ_BDM(21,JO).NE.2             ) THEN
          ZPSTA = Z_DONNEES(21,JO)
          IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQCV = I_CQ_BDM(21,JO)
        ENDIF

        IPRESCD = 5
        IF ( ZPSTA.NE.RABSO ) THEN
          IPRESCD = 1
        ELSE IF ( ZPMER.NE.RABSO ) THEN
          IPRESCD = 0
        ELSE IF ( Z_DONNEES(22,JO).NE.RABSI ) THEN
          IF ( NINT(Z_DONNEES(22,JO)).EQ.85000. ) THEN
            IPRESCD = 2
          ELSE IF ( NINT(Z_DONNEES(22,JO)).EQ.70000. ) THEN
            IPRESCD = 3
          ELSE IF ( NINT(Z_DONNEES(22,JO)).EQ.90000. ) THEN
            IPRESCD = 9
          ELSE IF ( NINT(Z_DONNEES(22,JO)).EQ.100000. ) THEN
            IPRESCD = 10
          ELSE IF ( NINT(Z_DONNEES(22,JO)).EQ.50000. ) THEN
            IPRESCD = 11
          ELSE IF ( NINT(Z_DONNEES(22,JO)).EQ.92500. ) THEN
            IPRESCD = 12
          ENDIF
        ENDIF

        ISTD = ISTD + IPRESCD*100000

!  Saisie des wagons
!  -----------------

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres

        INBP = 0

!  geopotentiel

        IF ( ( ZPMER.NE.RABSO.AND.ZALT.NE.RABSO.AND.ZALT.LT.ZALTSY )
     &  .OR. ( (IITY.EQ.NSHSCD.OR.IITY.EQ.NATSHS).AND.ZPMER.NE.RABSO )
     &     ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(3)
          ZPOB(INBP) = - ZPMER
          ZVAR(INBP) = 0.
          ICQPA      = 3
          IF ( I_CQ_BDM(24,JO).NE.NABSI )  ICQPA = I_CQ_BDM(24,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( ZALT.NE.RABSO .AND. I_CQ_BDM(20,JO).NE.2 .AND.
     &                ZPSTA.NE.RABSO            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(3)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = ZALT * RG
          ICQPA      = 3
          IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQPA = I_CQ_BDM(20,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( ZALT.NE.RABSO .AND. I_CQ_BDM(20,JO).NE.2 .AND.
     &            Z_DONNEES(22,JO).NE.RABSI .AND.
     &            Z_DONNEES(23,JO).NE.RABSI .AND.
     &            I_CQ_BDM(22,JO).NE.2      .AND.
     &            I_CQ_BDM(23,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(3)
          ZPOB(INBP) = Z_DONNEES(22,JO)
          ZVAR(INBP) = Z_DONNEES(23,JO)
          ICQCVB     = 3
          ICQPA      = 3
          IF ( I_CQ_BDM(22,JO).NE.NABSI ) ICQCVB = I_CQ_BDM(22,JO)
          IF ( I_CQ_BDM(23,JO).NE.NABSI ) ICQPA  = I_CQ_BDM(23,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

!  temperature a 2m

        IF ( Z_DONNEES(29,JO).NE.RABSI.AND.I_CQ_BDM(29,JO).NE.2 ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(10)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = Z_DONNEES(29,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(29,JO).NE.NABSI ) ICQPA = I_CQ_BDM(29,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

!  humidite relative a 2m via la temperature du point de rosee a 2m
!  ajout de l'humidite specifique

        ZT  = RABSI
        ZTD = RABSI

        IF ( Z_DONNEES(29,JO).NE.RABSI .AND.
     &       Z_DONNEES(30,JO).NE.RABSI .AND.
     &       I_CQ_BDM(29,JO).NE.2      .AND.
     &       I_CQ_BDM(30,JO).NE.2      .AND.
     &           Z_DONNEES(30,JO).LE.Z_DONNEES(29,JO) ) THEN
          ZT   = Z_DONNEES(29,JO)
          ZTD  = Z_DONNEES(30,JO)
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(7)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = NINT( 100. * ( EW(ZTD) / EW(ZT) ) )
          ZHU        = ZVAR(INBP) / 100.
          ICQPA      = 3
          IF ( I_CQ_BDM(30,JO).NE.NABSI ) ICQPA = I_CQ_BDM(30,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
          IF ( LRH2Q .AND. ZPSTA.NE.RABSO ) THEN
            ZDELTA = MAX( 0. , SIGN(1.,RTT-ZT) )
            ZES    = FOEW(ZT,ZDELTA)
            ZESOP  = ZES / ZPSTA
            ZQS    = FOQS(ZESOP)
            ZQ     = FOQS(ZHU*ZESOP)
            ZHUEE  = 0.10
            ZQEEFH = ZQS * ZHUEE
!           ZTEE   = ...
!           ZQEEFT = FODQS(ZQS,ZESOP,FODLEW(ZT,ZDELTA))
!           ZQEEFT = ZQEEFT * ZHU * ZTEE
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(63)
            ZPRL(INBP) = ZQEEFH
            ZPOB(INBP) = ZPSTA
            ZVAR(INBP) = ZQ
            IFLG(INBP) = IFLG(INBP-1)
          ENDIF
        ENDIF

!  direction et force du vent

        IF ( Z_DONNEES(27,JO).NE.RABSI .AND.
     &       Z_DONNEES(28,JO).NE.RABSI .AND.
     &       Z_DONNEES(27,JO).NE.400.  .AND.
     &       I_CQ_BDM(27,JO).NE.2      .AND.
     &       I_CQ_BDM(28,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(56)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = Z_DONNEES(28,JO)
          ZVAR(INBP) = Z_DONNEES(27,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(27,JO).NE.NABSI ) ICQPA = I_CQ_BDM(27,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

!  nebulosite totale

        IF ( Z_DONNEES(36,JO).NE.RABSI .AND.
     &       I_CQ_BDM(36,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(45)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = Z_DONNEES(36,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(36,JO).NE.NABSI ) ICQPA = I_CQ_BDM(36,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

!  temperature de surface de la mer

        IF ( Z_DONNEES(52,JO).NE.RABSI .AND.
     &       I_CQ_BDM(52,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(12)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = Z_DONNEES(52,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(52,JO).NE.NABSI ) ICQPA = I_CQ_BDM(52,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

!  hauteur de la couche de neige

        IF ( Z_DONNEES(78,JO).NE.RABSI ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(46)
          ZPOB(INBP) = ZPSTA
          ZVAR(INBP) = Z_DONNEES(78,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(78,JO).NE.NABSI ) ICQPA = I_CQ_BDM(78,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

!  precipitations

        IF ( Z_DONNEES(48,JO).NE.RABSI .AND.
     &       I_CQ_BDM(48,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 6. * 3600.
          ZVAR(INBP) = Z_DONNEES(48,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(48,JO).NE.NABSI ) ICQPA = I_CQ_BDM(48,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(47,JO).NE.RABSI .AND.
     &            I_CQ_BDM(47,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 3. * 3600.
          ZVAR(INBP) = Z_DONNEES(47,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(47,JO).NE.NABSI ) ICQPA = I_CQ_BDM(47,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(49,JO).NE.RABSI .AND.
     &            I_CQ_BDM(49,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 12. * 3600.
          ZVAR(INBP) = Z_DONNEES(49,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(49,JO).NE.NABSI ) ICQPA = I_CQ_BDM(49,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(50,JO).NE.RABSI .AND.
     &            I_CQ_BDM(50,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 24. * 3600.
          ZVAR(INBP) = Z_DONNEES(50,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(50,JO).NE.NABSI ) ICQPA = I_CQ_BDM(50,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(42,JO).NE.RABSI .AND.
     &            I_CQ_BDM(42,JO).NE.2      .AND.
     &            Z_DONNEES(43,JO).NE.RABSI .AND.
     &            I_CQ_BDM(43,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = Z_DONNEES(42,JO) * 3600.
          ZVAR(INBP) = Z_DONNEES(43,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(43,JO).NE.NABSI ) ICQPA = I_CQ_BDM(43,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(44,JO).NE.RABSI .AND.
     &            I_CQ_BDM(44,JO).NE.2      .AND.
     &            Z_DONNEES(45,JO).NE.RABSI .AND.
     &            I_CQ_BDM(45,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = Z_DONNEES(44,JO) * 3600.
          ZVAR(INBP) = Z_DONNEES(45,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(45,JO).NE.NABSI ) ICQPA = I_CQ_BDM(45,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ELSE IF ( Z_DONNEES(46,JO).NE.RABSI .AND.
     &            I_CQ_BDM(46,JO).NE.2            ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(34)
          ZPOB(INBP) = ZPSTA
          ZPRL(INBP) = 3600.
          ZVAR(INBP) = Z_DONNEES(46,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(46,JO).NE.NABSI ) ICQPA = I_CQ_BDM(46,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
        ENDIF

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + INBP
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

      RETURN
      END
# 1 "ext_synor.f"
      SUBROUTINE EXT_SYNOR(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
C-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
C

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 7 "ext_synor.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 8 "ext_synor.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 9 "ext_synor.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 10 "ext_synor.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 11 "ext_synor.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 12 "ext_synor.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 13 "ext_synor.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 14 "ext_synor.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 15 "ext_synor.f"
C
      PARAMETER ( JP_NBX_PAR = 10       )
C
      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10
C
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(100,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(100,KNBMESS)
C
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
C
      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
C

# 1 "yomfthermo.h"
C-----------------------------------------------------------------------
C  CD YOMFTHERMO : comdeck contenant les functions ilnine des fonctions
C  -------------   thermodynamiques
C  Auteur        : Ph. Caille                                  11/97
C-----------------------------------------------------------------------
C  fonctions thermodynamiques absolues
C  -----------------------------------
C  RLV : chaleur latente de vaporisation
C  RLS : chaleur latente de sublimation
C  RLF : chaleur latente de fusion
C  ESW : saturation en presence d'eau
C  ESS : saturation en presence de glace
C  ES  : saturation (si T > RTT eau, si T < RTT glace)
C
C  PTARG : temperature
C
      RLV(PTARG) = RLVTT + ( RCPV - RCW ) * ( PTARG - RTT )
      RLS(PTARG) = RLSTT + ( RCPV - RCS ) * ( PTARG - RTT )
      RLF(PTARG) = RLS(PTARG) - RLV(PTARG)
      ESW(PTARG) = EXP( RALPW - RBETW/PTARG - RGAMW*LOG(PTARG) )
      ESS(PTARG) = EXP( RALPS - RBETS/PTARG - RGAMS*LOG(PTARG) )
      ES (PTARG) = EXP(
     S           (RALPW+RALPD*MAX(0.,SIGN(1.,RTT-PTARG)))
     S          -(RBETW+RBETD*MAX(0.,SIGN(1.,RTT-PTARG)))/PTARG
     S          -(RGAMW+RGAMD*MAX(0.,SIGN(1.,RTT-PTARG)))*LOG(PTARG))
C-----------------------------------------------------------------------
C  fonctions thermodynamiques definies de la physique
C
C  Tension de vapeur saturante
C  ---------------------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FOEW ( PTARG,PDELARG ) = EXP (
     S     ( RALPW+PDELARG*RALPD )
     S   - ( RBETW+PDELARG*RBETD ) / PTARG
     S   - ( RGAMW+PDELARG*RGAMD ) * LOG(PTARG) )
C
C  fonction derive du logarithme neperien de la precedente
C  -------------------------------------------------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FODLEW ( PTARG,PDELARG ) = (
     S       ( RBETW+PDELARG*RBETD )
     S     - ( RGAMW+PDELARG*RGAMD ) * PTARG )
     S     / ( PTARG*PTARG )
C
C  Humidite specifique saturante
C  -----------------------------
C  PESPFAR : rapport FOEW sur pression
C
      FOQS ( PESPFAR ) = PESPFAR / ( 1.+RETV*MAX(0.,(1.-PESPFAR)) )
C
C  fonction derivee en temperature de la precedente (FOQS)
C  -------------------------------------------------------
C  PQSFARG : FOQS
C  PESPFAR : rapport FOEW sur pression
C  PDLEFAR : FODLEW
C
      FODQS ( PQSFARG,PESPFAR,PDLEFAR ) = ( PQSFARG
     *    * (1.-PQSFARG)*PDLEFAR ) / (1.-PESPFAR)
C
C  Chaleur latente
C  ---------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FOLH ( PTARG,PDELARG ) =  RV * (
     *     ( RBETW+PDELARG*RBETD )
     *   - ( RGAMW+PDELARG*RGAMD ) * PTARG )
C-----------------------------------------------------------------------
# 38 "ext_synor.f"

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 39 "ext_synor.f"
C
      EW(T) = EXP( 60.22274788372                                    -
     S             27.60156807553*AMAX1(0.,SIGN(1.,273.16-T))        -
     S             ( 6822.400210096 -
     S               526.9788711908*AMAX1(0.,SIGN(1.,273.16-T)) )/T  -
     S             ALOG(T)*( 5.139266694451 -
     S               4.576133536908*AMAX1(0.,SIGN(1.,273.16-T)) )      )
C
      KNBMECR = 0
      KPLEIN  = 0
C
      ZALTSY  = 500.
C
      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1
C
      ICQUN   = 1
C
C-----------------------------------------------------------------------
C
C  Initialisations des arguments de la fonction d'extraction
C  ---------------------------------------------------------
C
      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(1)
      CL_MAX_DATE         = CDATFIN(1)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '
C
      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS
C
      DL_MIN_LAT  = PLATS
      DL_MAX_LAT  = PLATN
      DL_MIN_LON  = PLONO
      DL_MAX_LON  = PLONE
C
      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     S '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     S '                                                     '
         DO J1=1,100
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO
C
C-----------------------------------------------------------------------
C
C  Extraction
C  ----------
C
 100  CONTINUE
C
      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '
C
      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     S                       CL_MAX_DATE , CL_AUTORISATION ,
     S                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     S                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     S                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     S                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     S                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     S                       I_NBRE_STAT , I_CODE_RETOUR_EXT )
C
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '
C
         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     S        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF
C
      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN
C
C-----------------------------------------------------------------------
C
C  Traitements
C  -----------
C
 200  CONTINUE
C
         DO 202 JO=1,I_NB_MESS
	 IRLN    = NABSO
         IOTP    = NABSO
         IOCH    = NABSO
         ZLAT    = RABSO
         ZLON    = RABSO
         IDAT    = NABSO
         IETM    = NABSO
         ZALT    = RABSO
         INLV    = NABSO
         IRFL    = 11111
         ISTD    = 0
         CLINDIC = 12H '        '
         CLLAT   = 12H
         CLLON   = 12H
         ICQLAT  = 1
         ICQLON  = 1
         ICQDAT  = 1
         ICQETM  = 1
         ICQALT  = 1
C
            DO 201 JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
 201        CONTINUE
C
C  Saisie de la locomotive
C
         IOTP = NSYNOP
         ZLAT = Z_DONNEES(14,JO)
         ZLON = Z_DONNEES(15,JO)
         IF ( I_CQ_BDM(14,JO).EQ.2 .OR. I_CQ_BDM(15,JO).EQ.2 ) GOTO 202
         WRITE (CLLAT(2:11),'(F10.5)') ZLAT
         WRITE (CLLON(2:11),'(F10.5)') ZLON
         IOCH    = 0
         ITYPSTA = 3
         IZERO   = 0
         IF (Z_DONNEES(8,JO).NE.RABSI) ITYPSTA = NINT(Z_DONNEES(8,JO))
         CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPSTA,IZERO,IZERO,IZERO,
     S                     IZERO,IZERO,IZERO,ZLAT,IOCH)
         IDAT = NINT( Z_DONNEES( 9,JO) ) * 10000  +
     S          NINT( Z_DONNEES(10,JO) ) * 100    +
     S          NINT( Z_DONNEES(11,JO) )
         IETM = NINT( Z_DONNEES(12,JO) ) * 10000  +
     S          NINT( Z_DONNEES(13,JO) ) * 100
         IINDIC = NINT(Z_DONNEES(1,JO))*1000000 + NINT(Z_DONNEES(2,JO))
         WRITE (CLINDIC(3:10),'(I8.8)') IINDIC
         IF ( Z_DONNEES(16,JO).NE.RABSI ) ZALT = Z_DONNEES(16,JO)
C
         IF ( I_CQ_BDM(14,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(14,JO))
         IF ( I_CQ_BDM(15,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(15,JO))
         IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(16,JO))
         IF ( I_CQ_BDM( 9,JO).NE.NABSI .AND. I_CQ_BDM(10,JO).NE.NABSI
     S        .AND. I_CQ_BDM(11,JO).NE.NABSI )
     S      ICQDAT = MAX0( INCQ(I_CQ_BDM(9,JO)) ,
     S                     MAX0( INCQ(I_CQ_BDM(10,JO)) ,
     S                           INCQ(I_CQ_BDM(11,JO)) ) )
         IF ( I_CQ_BDM(12,JO).NE.NABSI .AND. I_CQ_BDM(13,JO).NE.NABSI )
     S      ICQETM = MAX0(INCQ(I_CQ_BDM(12,JO)),INCQ(I_CQ_BDM(13,JO)))
         IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     S          ICQLAT
C
         IF ( Z_DONNEES(6,JO).NE.RABSI )
     S      ISTD = INT(Z_DONNEES(6,JO)+REPSILON)

         ZPSTA = RABSO
         ZPMER = RABSO
         ZNIVP = RABSO
         ZGEOP = RABSO
         ICQCV = 3
C
            IF ( Z_DONNEES(17,JO).NE.RABSI .AND.
     S           I_CQ_BDM(17,JO).NE.2             ) THEN
               ZPSTA = Z_DONNEES(17,JO)
               IF ( I_CQ_BDM(17,JO).NE.NABSI ) ICQCV = I_CQ_BDM(17,JO)
            ENDIF
C
            IF ( Z_DONNEES(18,JO).NE.RABSI .AND.
     S                I_CQ_BDM(18,JO).NE.2             ) THEN
               ZPMER = Z_DONNEES(18,JO)
            ENDIF
C
            IF ( Z_DONNEES(19,JO).NE.RABSI .AND.
     S           Z_DONNEES(20,JO).NE.RABSI .AND.
     S           I_CQ_BDM(19,JO).NE.2 .AND. I_CQ_BDM(20,JO).NE.2 ) THEN
               ZNIVP = Z_DONNEES(19,JO)
               ZGEOP = Z_DONNEES(20,JO)
            ENDIF

        IPRESCD = 5
        IF ( ZPSTA.NE.RABSO ) THEN
          IPRESCD = 1
        ELSE IF ( ZPMER.NE.RABSO ) THEN
          IPRESCD = 0
        ELSE IF ( Z_DONNEES(19,JO).NE.RABSI ) THEN
          IF ( NINT(Z_DONNEES(19,JO)).EQ.85000. ) THEN
            IPRESCD = 2
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.70000. ) THEN
            IPRESCD = 3
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.90000. ) THEN
            IPRESCD = 9
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.100000. ) THEN
            IPRESCD = 10
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.50000. ) THEN
            IPRESCD = 11
          ELSE IF ( NINT(Z_DONNEES(19,JO)).EQ.92500. ) THEN
            IPRESCD = 12
          ENDIF
        ENDIF

        ISTD = ISTD + IPRESCD*100000

!  Saisie des wagons
!  -----------------

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

         INBP = 0
C
C  geopotentiel
C
            IF ( ZPMER.NE.RABSO .AND.
     S           ZALT.NE.RABSO  .AND. ZALT.LT.ZALTSY ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(3)
               ZPOB(INBP) = - ZPMER
               ZVAR(INBP) = 0.
               ICQPA      = 3
               IF ( I_CQ_BDM(18,JO).NE.NABSI ) ICQPA = I_CQ_BDM(18,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( ZALT.NE.RABSO        .AND.
     S                I_CQ_BDM(16,JO).NE.2 .AND.
     S                ZPSTA.NE.RABSO            ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(3)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = ZALT * RG
               ICQPA      = 3
               IF ( I_CQ_BDM(16,JO).NE.NABSI ) ICQPA = I_CQ_BDM(16,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( ZNIVP.NE.RABSO .AND. ZGEOP.NE.RABSO ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(3)
               ZPOB(INBP) = ZNIVP
               ZVAR(INBP) = ZGEOP
               ICQPA      = 3
               IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQPA = I_CQ_BDM(20,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  temperature a 2m
C
            IF ( Z_DONNEES(25,JO).NE.RABSI .AND.
     S           I_CQ_BDM(25,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(10)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(25,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(25,JO).NE.NABSI ) ICQPA = I_CQ_BDM(25,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  humidite relative a 2m via la temperature du point de rosee a 2m
C  ajout de l'humidite specifique
C
         ZT  = RABSI
         ZTD = RABSI
C
            IF ( Z_DONNEES(25,JO).NE.RABSI .AND.
     S           Z_DONNEES(26,JO).NE.RABSI .AND.
     S           I_CQ_BDM(25,JO).NE.2       .AND.
     S           I_CQ_BDM(26,JO).NE.2       .AND.
     S           Z_DONNEES(26,JO).LE.Z_DONNEES(25,JO) ) THEN
               ZT   = Z_DONNEES(25,JO)
               ZTD  = Z_DONNEES(26,JO)
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(7)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = NINT( 100. * ( EW( ZTD ) / EW( ZT ) ) )
               ZHU        = ZVAR(INBP) / 100.
               ICQPA      = 3
               IF ( I_CQ_BDM(26,JO).NE.NABSI ) ICQPA = I_CQ_BDM(26,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
               IF ( LRH2Q .AND. ZPSTA.NE.RABSO ) THEN
                  ZDELTA = MAX( 0. , SIGN(1.,RTT-ZT) )
                  ZES    = FOEW(ZT,ZDELTA)
                  ZESOP  = ZES / ZPSTA
                  ZQS    = FOQS(ZESOP)
                  ZQ     = FOQS(ZHU*ZESOP)
                  ZHUEE  = 0.10
                  ZQEEFH = ZQS * ZHUEE
C                  ZTEE   = ...
C                  ZQEEFT = FODQS(ZQS,ZESOP,FODLEW(ZT,ZDELTA))
C                  ZQEEFT = ZQEEFT * ZHU * ZTEE
                  INBP = INBP + 1
                  IVNM(INBP) = NVNUMB(63)
                  ZPRL(INBP) = ZQEEFH
                  ZPOB(INBP) = ZPSTA
                  ZVAR(INBP) = ZQ
                  IFLG(INBP) = IFLG(INBP-1)
               ENDIF
            ENDIF
C
C  direction et force du vent
C
            IF ( Z_DONNEES(23,JO).NE.RABSI .AND.
     S           Z_DONNEES(24,JO).NE.RABSI .AND.
     S           Z_DONNEES(23,JO).NE.400.   .AND.
     S           I_CQ_BDM(23,JO).NE.2       .AND.
     S           I_CQ_BDM(24,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(56)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = Z_DONNEES(24,JO)
               ZVAR(INBP) = Z_DONNEES(23,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(23,JO).NE.NABSI ) ICQPA = I_CQ_BDM(23,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  nebulosite totale
C
            IF ( Z_DONNEES(28,JO).NE.RABSI .AND.
     S           I_CQ_BDM(28,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(45)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(28,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(28,JO).NE.NABSI ) ICQPA = I_CQ_BDM(28,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  hauteur de la couche de neige
C
            IF ( Z_DONNEES(40,JO).NE.RABSI .AND.
     S           I_CQ_BDM(40,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(46)
               ZPOB(INBP) = ZPSTA
               ZVAR(INBP) = Z_DONNEES(40,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(40,JO).NE.NABSI ) ICQPA = I_CQ_BDM(40,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
C  precipitations
C
            IF ( Z_DONNEES(33,JO).NE.RABSI .AND.
     S           I_CQ_BDM(33,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 6. * 3600.
               ZVAR(INBP) = Z_DONNEES(33,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(33,JO).NE.NABSI ) ICQPA = I_CQ_BDM(33,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(32,JO).NE.RABSI .AND.
     S                I_CQ_BDM(32,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 3 * 3600.
               ZVAR(INBP) = Z_DONNEES(32,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(32,JO).NE.NABSI ) ICQPA = I_CQ_BDM(32,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(34,JO).NE.RABSI .AND.
     S                I_CQ_BDM(34,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 12. * 3600.
               ZVAR(INBP) = Z_DONNEES(34,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(34,JO).NE.NABSI ) ICQPA = I_CQ_BDM(34,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(35,JO).NE.RABSI .AND.
     S                I_CQ_BDM(35,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 24. * 3600.
               ZVAR(INBP) = Z_DONNEES(35,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(35,JO).NE.NABSI ) ICQPA = I_CQ_BDM(35,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ELSE IF ( Z_DONNEES(31,JO).NE.RABSI .AND.
     S                I_CQ_BDM(31,JO).NE.2             ) THEN
               INBP = INBP + 1
               IVNM(INBP) = NVNUMB(34)
               ZPOB(INBP) = ZPSTA
               ZPRL(INBP) = 3600.
               ZVAR(INBP) = Z_DONNEES(31,JO)
               ICQPA      = 3
               IF ( I_CQ_BDM(31,JO).NE.NABSI ) ICQPA = I_CQ_BDM(31,JO)
               IFLG(INBP) = 0
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
               IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
C
         INLV = INBP
         IRLN = NCILET + INLV*NCILBO
C
C  Copie de l'observation sur le fichier d'obs.
C
            IF ( INBP.GT.0 ) THEN
               WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     S                          IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     S                          (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     S                          IFLG(J),J=1,INBP)
               KNBMECR = KNBMECR + 1
               KNBWAG  = KNBWAG + INBP
            ENDIF
C
 202     CONTINUE
C-----------------------------------------------------------------------
C
 300  RETURN
      END
# 1 "ext_temp.f"
      SUBROUTINE EXT_TEMP(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     S                    PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)


# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 7 "ext_temp.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 8 "ext_temp.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 9 "ext_temp.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 10 "ext_temp.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 11 "ext_temp.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 12 "ext_temp.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 13 "ext_temp.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 14 "ext_temp.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 15 "ext_temp.f"

      PARAMETER ( JP_NBX_PAR = 10000  )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(1200,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(1200,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC*12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INCQ(0:3)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

      REAL       ZPSTD(19)


# 1 "yomfthermo.h"
C-----------------------------------------------------------------------
C  CD YOMFTHERMO : comdeck contenant les functions ilnine des fonctions
C  -------------   thermodynamiques
C  Auteur        : Ph. Caille                                  11/97
C-----------------------------------------------------------------------
C  fonctions thermodynamiques absolues
C  -----------------------------------
C  RLV : chaleur latente de vaporisation
C  RLS : chaleur latente de sublimation
C  RLF : chaleur latente de fusion
C  ESW : saturation en presence d'eau
C  ESS : saturation en presence de glace
C  ES  : saturation (si T > RTT eau, si T < RTT glace)
C
C  PTARG : temperature
C
      RLV(PTARG) = RLVTT + ( RCPV - RCW ) * ( PTARG - RTT )
      RLS(PTARG) = RLSTT + ( RCPV - RCS ) * ( PTARG - RTT )
      RLF(PTARG) = RLS(PTARG) - RLV(PTARG)
      ESW(PTARG) = EXP( RALPW - RBETW/PTARG - RGAMW*LOG(PTARG) )
      ESS(PTARG) = EXP( RALPS - RBETS/PTARG - RGAMS*LOG(PTARG) )
      ES (PTARG) = EXP(
     S           (RALPW+RALPD*MAX(0.,SIGN(1.,RTT-PTARG)))
     S          -(RBETW+RBETD*MAX(0.,SIGN(1.,RTT-PTARG)))/PTARG
     S          -(RGAMW+RGAMD*MAX(0.,SIGN(1.,RTT-PTARG)))*LOG(PTARG))
C-----------------------------------------------------------------------
C  fonctions thermodynamiques definies de la physique
C
C  Tension de vapeur saturante
C  ---------------------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FOEW ( PTARG,PDELARG ) = EXP (
     S     ( RALPW+PDELARG*RALPD )
     S   - ( RBETW+PDELARG*RBETD ) / PTARG
     S   - ( RGAMW+PDELARG*RGAMD ) * LOG(PTARG) )
C
C  fonction derive du logarithme neperien de la precedente
C  -------------------------------------------------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FODLEW ( PTARG,PDELARG ) = (
     S       ( RBETW+PDELARG*RBETD )
     S     - ( RGAMW+PDELARG*RGAMD ) * PTARG )
     S     / ( PTARG*PTARG )
C
C  Humidite specifique saturante
C  -----------------------------
C  PESPFAR : rapport FOEW sur pression
C
      FOQS ( PESPFAR ) = PESPFAR / ( 1.+RETV*MAX(0.,(1.-PESPFAR)) )
C
C  fonction derivee en temperature de la precedente (FOQS)
C  -------------------------------------------------------
C  PQSFARG : FOQS
C  PESPFAR : rapport FOEW sur pression
C  PDLEFAR : FODLEW
C
      FODQS ( PQSFARG,PESPFAR,PDLEFAR ) = ( PQSFARG
     *    * (1.-PQSFARG)*PDLEFAR ) / (1.-PESPFAR)
C
C  Chaleur latente
C  ---------------
C  PTARG   : temperature
C  PDELARG : 0 si eau, quel que soit PTARG
C            1 si glace, quel que soit PTARG
C
      FOLH ( PTARG,PDELARG ) =  RV * (
     *     ( RBETW+PDELARG*RBETD )
     *   - ( RGAMW+PDELARG*RGAMD ) * PTARG )
C-----------------------------------------------------------------------
# 40 "ext_temp.f"

# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 41 "ext_temp.f"

      EW(T) = EXP( 60.22274788372
     &             - 6822.400210096/T - 5.139266694451*ALOG(T) )

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICQUN   = 1

      ZPSTD( 1) = 100000.
      ZPSTD( 2) =  95000.
      ZPSTD( 3) =  92500.
      ZPSTD( 4) =  90000.
      ZPSTD( 5) =  85000.
      ZPSTD( 6) =  70000.
      ZPSTD( 7) =  60000.
      ZPSTD( 8) =  50000.
      ZPSTD( 9) =  40000.
      ZPSTD(10) =  30000.
      ZPSTD(11) =  25000.
      ZPSTD(12) =  20000.
      ZPSTD(13) =  15000.
      ZPSTD(14) =  10000.
      ZPSTD(15) =   7000.
      ZPSTD(16) =   5000.
      ZPSTD(17) =   3000.
      ZPSTD(18) =   2000.
      ZPSTD(19) =   1000.

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '

      IF ( CDTYPM.EQ.'TEMPDROP  ' ) THEN
        CL_MIN_DATE = CDATDEB(3)
        CL_MAX_DATE = CDATFIN(3)
      ELSE
        CL_MIN_DATE = CDATDEB(2)
        CL_MAX_DATE = CDATFIN(2)
      ENDIF

      CL_AUTORISATION   = 'OPER                          '
      CL_LAST_ARRIVED   = 'Y'
      CL_LISTE_STAT(1)  = 'NULL'
      CL_LISTE_PARAM(1) = 'NULL           '

      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS

      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE

      DO J2=1,KNBMESS
        CL_DONNEES(1,J2) = '                              '//
     &    '                                                     '
        CL_DONNEES(2,J2) = '                              '//
     &    '                                                     '
        CL_DONNEES(3,J2) = '                              '//
     &    '                                                     '
        CL_DONNEES(4,J2) = '                              '//
     &    '                                                     '
        CL_DONNEES(5,J2) = '                              '//
     &    '                                                     '
        DO J1=1,1200
          Z_DONNEES(J1,J2) = RABSI
          I_CQ_BDM(J1,J2)  = NABSI
        ENDDO
      ENDDO

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                       CL_MAX_DATE , CL_AUTORISATION ,
     &                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     &                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     &                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     &                       I_NBRE_STAT , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

      IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     &     I_CODE_RETOUR_EXT.NE.1       ) THEN
        PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101    FORMAT(/,' Probleme lors de l''extraction des ',A10,
     &         ' I_CODE_RETOUR_EXT = ',I2,/)
        RETURN
      ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

      OBS_BCLE: DO JO=1,I_NB_MESS
        IRLN    = NABSO
        IOTP    = NABSO
        IOCH    = NABSO
        ZLAT    = RABSO
        ZLON    = RABSO
        IDAT    = NABSO
        IETM    = NABSO
        ZALT    = RABSO
        INLV    = NABSO
        IRFL    = 11111
        ISTD    = 0
        CLINDIC = 12H '        '
        CLLAT   = 12H
        CLLON   = 12H
        ICQLAT  = 1
        ICQLON  = 1
        ICQDAT  = 1
        ICQETM  = 1
        ICQALT  = 1

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NTEMP
        ZLAT = Z_DONNEES(19,JO)
        ZLON = Z_DONNEES(20,JO)
        IF ( I_CQ_BDM(19,JO).EQ.2 .OR. I_CQ_BDM(20,JO).EQ.2 )
     &    CYCLE OBS_BCLE
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH   = 0
        IZERO  = 0
        ITYPRS = 255
        IF (Z_DONNEES(12,JO).NE.RABSI) ITYPRS = NINT(Z_DONNEES(12,JO))
        CALL OULAN_CAROBS(IOTP,CDTYPM,ITYPRS,IZERO,IZERO,IZERO,
     &                     IZERO,IZERO,IZERO,ZLAT,IOCH)
        IDAT   = NINT( Z_DONNEES(14,JO) ) * 10000  +
     &           NINT( Z_DONNEES(15,JO) ) * 100    +
     &           NINT( Z_DONNEES(16,JO) )
        IETM = NINT( Z_DONNEES(17,JO) ) * 10000  +
     &         NINT( Z_DONNEES(18,JO) ) * 100
        ILPREN = 1
        IF ( CDTYPM.EQ.'TEMPDROP  ' ) THEN
          IF ( Z_DONNEES(30,JO).NE.RABSI .AND.
     &         Z_DONNEES(31,JO).NE.RABSI       ) THEN
            IETMHH = NINT( Z_DONNEES(30,JO) )
            IETMMN = NINT( Z_DONNEES(31,JO) )
          ELSE
            IETMHH = NINT( Z_DONNEES(17,JO) )
            IETMMN = NINT( Z_DONNEES(18,JO) )
          ENDIF
          IDHR = IABS( NRESO - IETMHH )
          IF ( IDAT.EQ.NDATE .AND. IDHR.LE.3 ) THEN
            IDIFF = IABS( NRESO*60 - (IETMHH*60+IETMMN) )
          ELSE
            IDIFF = 1440 - (IETMHH*60+IETMMN)
          ENDIF
          IF ( IDIFF.GT.30 ) ILPREN = 0
        ENDIF
        IF ( ILPREN.EQ.0 ) CYCLE OBS_BCLE

        IF ( Z_DONNEES(3,JO).EQ.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(1,JO) ) * 1000  +
     &             NINT( Z_DONNEES(2,JO) )
          WRITE (CLINDIC(3:7),'(I5.5)') IINDIC
        ELSE
          IVALCL = NINT( Z_DONNEES(3,JO) )
          INOCL  = IVALCL / 1000
          ILNCL  = MOD( IVALCL , 1000 )
          IF ( ILNCL.GE.8 ) THEN
            CLINDIC(3:10) = CL_DONNEES(INOCL,JO)(1:8)
          ELSE
            CLINDIC(3:2+ILNCL) = CL_DONNEES(INOCL,JO)(1:ILNCL)
          ENDIF
        ENDIF

        IF ( Z_DONNEES(21,JO).NE.RABSI ) ZALT = Z_DONNEES(21,JO)

        IF ( I_CQ_BDM(19,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(19,JO))
        IF ( I_CQ_BDM(20,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(20,JO))
        IF ( I_CQ_BDM(21,JO).NE.NABSI ) ICQALT = INCQ(I_CQ_BDM(21,JO))
        IF ( I_CQ_BDM(14,JO).NE.NABSI .AND. I_CQ_BDM(15,JO).NE.NABSI
     &       .AND. I_CQ_BDM(16,JO).NE.NABSI )
     &    ICQDAT = MAX0( INCQ(I_CQ_BDM(14,JO)) ,
     &                   MAX0( INCQ(I_CQ_BDM(15,JO)) ,
     &                         INCQ(I_CQ_BDM(16,JO)) ) )
        IF ( I_CQ_BDM(17,JO).NE.NABSI .AND. I_CQ_BDM(18,JO).NE.NABSI )
     &    ICQETM = MAX0(INCQ(I_CQ_BDM(17,JO)),INCQ(I_CQ_BDM(18,JO)))
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT

        IF ( Z_DONNEES(7,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(7,JO)+REPSILON)

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit     5     niveau significatif en vent
!     bit     6     niveau significatif en temperature
!     bit     7     niveau de vent maximal
!     bit     8     niveau tropopause
!     bit     9     niveau standard
!     bit    10     niveau de surface
!     bit    11     information manquante
!     bit    12     coordonnee verticale en Pascals
!     bit    13     coordonnee verticale en metres
!     bits 14 et 15 = 0 si partie A
!                   = 1 si partie B
!                   = 2 si partie C
!                   = 3 si partie D

        INBNIV = INT( Z_DONNEES(33,JO) )
        IF ( INBNIV.EQ.0 .OR. INBNIV.EQ.NABSI ) CYCLE OBS_BCLE
        INBP = 0

!  temperature de surface de la mer

        IF ( Z_DONNEES(32,JO).NE.RABSI .AND.
     S       I_CQ_BDM(32,JO).NE.2             ) THEN
          INBP = INBP + 1
          IVNM(INBP) = NVNUMB(12)
          ZVAR(INBP) = Z_DONNEES(32,JO)
          ICQPA      = 3
          IF ( I_CQ_BDM(32,JO).NE.NABSI ) ICQPA = I_CQ_BDM(32,JO)
          IFLG(INBP) = 0
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,10)
          IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
          IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
        ENDIF

        PAR_BCLE: DO JN=1,INBNIV
          ID = 33 + (JN-1)*7
          IF ( Z_DONNEES(ID+1,JO).EQ.RABSI .OR.
     &         I_CQ_BDM(ID+1,JO).EQ.2               ) CYCLE PAR_BCLE
          ZPNIV = Z_DONNEES(ID+1,JO)
          ICQNV = INT(Z_DONNEES(ID+2,JO))
          INSTD = KBITLU(ICQNV,6,1)
          ISURF = KBITLU(ICQNV,7,1)
          IF ( ZPNIV.GE.10000. ) THEN
            IF ( INSTD.EQ.1 ) THEN
              IPART = 0
            ELSE
              IPART = 1
            ENDIF
          ELSE
            IF ( INSTD.EQ.1 ) THEN
              IPART = 2
            ELSE
              IPART = 3
            ENDIF
          ENDIF
          ICQCV = 3
          IF ( I_CQ_BDM(ID+1,JO).NE.NABSI ) ICQCV = I_CQ_BDM(ID+1,JO)

!  geopotentiel

          IF ( Z_DONNEES(ID+3,JO).NE.RABSI .AND.
     &         I_CQ_BDM(ID+3,JO).NE.2             ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(3)
            ZPOB(INBP) = ZPNIV
            ZPRL(INBP) = RABSO
            ZVAR(INBP) = Z_DONNEES(ID+3,JO)
            ICQPA      = 3
            IF ( I_CQ_BDM(ID+3,JO).NE.NABSI )
     &           ICQPA = I_CQ_BDM(ID+3,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQNV, 5)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF

!  temperature

          IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.
     &         I_CQ_BDM(ID+4,JO).NE.2             ) THEN
            INBP = INBP + 1
            IF ( ISURF.EQ.1 ) THEN
              IVNM(INBP) = NVNUMB(10)
            ELSE
              IVNM(INBP) = NVNUMB(8)
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZVAR(INBP) = Z_DONNEES(ID+4,JO)
            ICQPA      = 3
            IF ( I_CQ_BDM(ID+4,JO).NE.NABSI )
     &           ICQPA = I_CQ_BDM(ID+4,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQNV, 5)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF

!  humidite relative via la temperature du point de rosee
!  ajout de l'humidite specifique

          ZT  = RABSI
          ZTD = RABSI

          IF ( Z_DONNEES(ID+4,JO).NE.RABSI .AND.
     &         Z_DONNEES(ID+5,JO).NE.RABSI .AND.
     &         I_CQ_BDM(ID+4,JO).NE.2       .AND.
     &         I_CQ_BDM(ID+5,JO).NE.2       .AND.
     &         Z_DONNEES(ID+5,JO).LE.Z_DONNEES(ID+4,JO) ) THEN
            ZT   = Z_DONNEES(ID+4,JO)
            ZTD  = Z_DONNEES(ID+5,JO)
            INBP = INBP + 1
            IF ( ISURF.EQ.1 ) THEN
              IVNM(INBP) = NVNUMB(7)
            ELSE
              IVNM(INBP) = NVNUMB(5)
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZVAR(INBP) = NINT( 100. * ( EW(ZTD) / EW(ZT) ) )
            ZHU        = ZVAR(INBP) / 100.
            ICQPA      = 3
            IF ( I_CQ_BDM(ID+5,JO).NE.NABSI )
     &        ICQPA = I_CQ_BDM(ID+5,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQNV, 5)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
            IF ( LRH2Q ) THEN
              ZDELTA = MAX( 0. , SIGN(1.,RTT-ZT) )
              ZES    = FOEW(ZT,ZDELTA)
              ZESOP  = ZES / ZPNIV
              ZQS    = FOQS(ZESOP)
              ZQ     = FOQS(ZHU*ZESOP)
              ZHUEE  = 0.14
              ZQEEFH = ZQS * ZHUEE
!             ZTEE   = ...
!             ZQEEFT = FODQS(ZQS,ZESOP,FODLEW(ZT,ZDELTA))
!             ZQEEFT = ZQEEFT * ZHU * ZTEE
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(63)
              ZPRL(INBP) = ZQEEFH
              ZPOB(INBP) = ZPNIV
              ZVAR(INBP) = ZQ
              IFLG(INBP) = IFLG(INBP-1)
            ENDIF
          ENDIF

!  direction et force du vent

          IF ( Z_DONNEES(ID+6,JO).NE.RABSI .AND.
     &         Z_DONNEES(ID+7,JO).NE.RABSI .AND.
     &         Z_DONNEES(ID+6,JO).NE.400.   .AND.
     &         I_CQ_BDM(ID+6,JO).NE.2       .AND.
     &         I_CQ_BDM(ID+7,JO).NE.2             ) THEN
            INBP = INBP + 1
            IF ( ISURF.EQ.1 ) THEN
              IVNM(INBP) = NVNUMB(56)
            ELSE
              IVNM(INBP) = NVNUMB(1)
            ENDIF
            ZPOB(INBP) = ZPNIV
            ZPRL(INBP) = Z_DONNEES(ID+7,JO)
            ZVAR(INBP) = Z_DONNEES(ID+6,JO)
            ICQPA      = 3
            IF ( I_CQ_BDM(ID+6,JO).NE.NABSI )
     &        ICQPA = I_CQ_BDM(ID+6,JO)
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV, 1)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA, 3)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQNV, 5)
            IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            IFLG(INBP) = KBITEC(IFLG(INBP),IPART,14)
          ENDIF

        ENDDO PAR_BCLE

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.0 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO OBS_BCLE

!-----------------------------------------------------------------------

      RETURN
      END
# 1 "ext_tovs.f"
      SUBROUTINE EXT_TOVS(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     &                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)


# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 7 "ext_tovs.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 8 "ext_tovs.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 9 "ext_tovs.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 10 "ext_tovs.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 11 "ext_tovs.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 12 "ext_tovs.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 13 "ext_tovs.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 14 "ext_tovs.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 15 "ext_tovs.f"

      PARAMETER ( JP_NBX_PAR = 50  )

      CHARACTER  CLLAT            *  12 , CLLON                   *   12
      CHARACTER  CDTYPM           *  10

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(120,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(120,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER  CLINDIC          * 12
      INTEGER    IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      REAL       ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

      INTEGER    ICLC(3,0:3),ILSQ(3,0:3),INCQ(0:3)
      INTEGER    ICODCN(0:63),ICODMI(0:3)


# 1 "yombitu.h"
C--------------------------------------------------------------------------
C  CD YOMBITU : fonctions "in-line" pour lecture et initialisation de bits
C--------------------------------------------------------------------------
C  KBITLU : lecture des KNBITS bits de la variable KVAR, a partir du
C           bit KBITPOS (en allant vers la gauche)
C  KBITEC : initialisation par la valeur KVAL du bit KBITPOS de la
C           variable KVAR
C--------------------------------------------------------------------------
      KINSER(KVAR,KVAL,KBITPOS)   = IOR(KVAR,ISHFT(KVAL,KBITPOS))
      KBITLU(KVAR,KBITPOS,KNBITS) = IBITS(KVAR,KBITPOS-1,KNBITS)
      KBITEC(KVAR,KVAL,KBITPOS)   = KINSER(KVAR,KVAL,KBITPOS-1)
      KBIT1OU0(KVAR,KVAL,KBITPOS) = KVAL*IBSET(KVAR,KBITPOS-1) +
     S                              (1-KVAL)*IBCLR(KVAR,KBITPOS-1)
# 41 "ext_tovs.f"

      KNBMECR = 0
      KPLEIN  = 0

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      IRETOVS = 0
      IPBSC1  = 0
      IPBSC2  = 0
      IPBLALO = 0
      IPBCOUV = 0

      ICODCN     = 0
      ICODCN(32) = 1
      ICODCN(16) = 2
      ICODCN( 8) = 3

      ICODMI     = 0
      ICODMI( 1) = 1

      ICQUN      = 1

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '

      I_PAS_DE_TPS      = 0
      I_NB_PARAM        = 0
      I_TYPE_SORTIE     = 3
      I_NBRE_STAT       = 0
      I_NB_MESS         = KNBMESS

      DL_MIN_LAT        = PLATS
      DL_MAX_LAT        = PLATN
      DL_MIN_LON        = PLONO
      DL_MAX_LON        = PLONE

      DO J2=1,KNBMESS
      CL_DONNEES(1,J2) = '                              '//
     & '                                                     '
      CL_DONNEES(2,J2) = '                              '//
     & '                                                     '
      CL_DONNEES(3,J2) = '                              '//
     & '                                                     '
      CL_DONNEES(4,J2) = '                              '//
     & '                                                     '
      CL_DONNEES(5,J2) = '                              '//
     & '                                                     '
         DO J1=1,120
            Z_DONNEES(J1,J2) = RABSI
            I_CQ_BDM(J1,J2)  = NABSI
         ENDDO
      ENDDO

      DO J1=1,3
         DO J2=0,3
            ICLC(J1,J2)  = 0
            ILSQ(J1,J2)  = 0
         ENDDO
      ENDDO

!-----------------------------------------------------------------------

!  Extraction
!  ----------

 100  CONTINUE

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM
      PRINT *,' '

      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                       CL_MAX_DATE , CL_AUTORISATION ,
     &                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                       CL_LISTE_PARAM , I_NB_PARAM , Z_DONNEES ,
     &                       CL_DONNEES , I_CQ_BDM , I_TYPE_SORTIE ,
     &                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                       DL_MIN_LON , DL_MAX_LON , CL_LISTE_STAT ,
     &                       I_NBRE_STAT , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     &        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

 200  CONTINUE

      DO JO=1,I_NB_MESS
        IRLN    = NABSO
        IOTP    = NABSO
        IOCH    = NABSO
        ZLAT    = RABSO
        ZLON    = RABSO
        IDAT    = NABSO
        IETM    = NABSO
        ZALT    = RABSO
        INLV    = NABSO
        IRFL    = 11111
        ISTD    = 0
        CLINDIC = 12H '        '
        CLLAT   = 12H
        CLLON   = 12H
        ICQLAT  = 1
        ICQLON  = 1
        ICQDAT  = 1
        ICQETM  = 1
        ICQALT  = 1
        ILSAUTE = 0

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSATEM
        ZLAT = Z_DONNEES(13,JO)
        ZLON = Z_DONNEES(14,JO)
        IF ( I_CQ_BDM(13,JO).EQ.2 .OR. I_CQ_BDM(14,JO).EQ.2 ) THEN
          IPBLALO = 1
          ILSAUTE = 1
        ENDIF
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH     = 0
        IZERO    = 0
        INUACOUV = 0
        IMETINV  = 0

        IF ( Z_DONNEES(17,JO).NE.RABSI ) THEN
          IMETHOD  = NINT( Z_DONNEES(17,JO) )
          IMETINV  = KBITLU(IMETHOD,7,2)
          INUACOUV = KBITLU(IMETHOD,1,6)
          INCV     = ICODCN(INUACOUV)
          IMTINV   = ICODMI(IMETINV)

!  inuacouv  32     incv  1  clair
!            16           2  partiellement couvert
!             8           3  nuageux
!             0           0  non defini

!  imetinv    2   imtinv  0
!             1           1

        ENDIF

        ISCAN = NINT(Z_DONNEES(18,JO))
        ISCAN = MOD(ISCAN,100)
        IF ( ISCAN.GT.56 .OR. ISCAN.LT.1 ) THEN
          IPBSC1  = IPBSC1 + 1
          ILSAUTE = 1
        ENDIF
        ISCAN = MAX(2,ISCAN)
        ISCAN = MIN(55,ISCAN)
        KSCPOS = 1 + (ISCAN-2)/3
        IF ( KSCPOS.LT.1 .OR. KSCPOS.GT.18 ) THEN
          IPBSC2 = IPBSC2 + 1
          ILSAUTE = 1
        ENDIF
        IF ( INCV.EQ.0 ) THEN
          IPBCOUV = IPBCOUV + 1
          ILSAUTE = 1
        ENDIF
        IF ( ILSAUTE.EQ.1 ) CYCLE

        IRETOVS = IRETOVS + 1

        CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,IZERO,
     &                    IZERO,INCV,IMTINV,ZLAT,IOCH)

        ITERMER = 3
        IF (Z_DONNEES(22,JO).NE.RABSI) ITERMER = NINT(Z_DONNEES(22,JO))
        IOCH    = IOCH + ITERMER*100000000

        IDAT = NINT( Z_DONNEES( 7,JO) ) * 10000  +
     &         NINT( Z_DONNEES( 8,JO) ) * 100    +
     &         NINT( Z_DONNEES( 9,JO) )
        IETM = NINT( Z_DONNEES(10,JO) ) * 10000  +
     &         NINT( Z_DONNEES(11,JO) ) * 100    +
     &         NINT( Z_DONNEES(12,JO) )
        INOSAT = 3
        IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(1,JO) )
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          IF ( IINDIC.EQ.203 ) THEN
            INOSAT = 1
          ELSE IF ( IINDIC.EQ.205 ) THEN
            INOSAT = 2
          ENDIF
        ENDIF

        IF ( I_CQ_BDM(13,JO).NE.NABSI ) ICQLAT = INCQ(I_CQ_BDM(13,JO))
        IF ( I_CQ_BDM(14,JO).NE.NABSI ) ICQLON = INCQ(I_CQ_BDM(14,JO))
        IF ( I_CQ_BDM(7,JO).NE.NABSI .AND. I_CQ_BDM(8,JO).NE.NABSI
     &       .AND. I_CQ_BDM(9,JO).NE.NABSI )
     &     ICQDAT = MAX0( INCQ(I_CQ_BDM(7,JO)) ,
     &                    MAX0( INCQ(I_CQ_BDM(8,JO)) ,
     &                          INCQ(I_CQ_BDM(9,JO)) ) )
        IF ( I_CQ_BDM(10,JO).NE.NABSI .AND. I_CQ_BDM(11,JO).NE.NABSI
     &       .AND. I_CQ_BDM(12,JO).NE.NABSI )
     &     ICQETM = MAX0( INCQ(I_CQ_BDM(10,JO)) ,
     &                    MAX0( INCQ(I_CQ_BDM(11,JO)) ,
     &                          INCQ(I_CQ_BDM(12,JO)) ) )
        IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 +
     &         ICQLAT

        IF ( Z_DONNEES(5,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(5,JO)+REPSILON)

        ICLC(INOSAT,INCV)     = ICLC(INOSAT,INCV) + 1
        ILSQ(INOSAT,ITERMER)  = ILSQ(INOSAT,ITERMER)  + 1

!  information auxiliaire

        IVNM(1) = NVNUMB(59)
        ZPOB(1) = Z_DONNEES(15,JO)
        ZPRL(1) = Z_DONNEES(16,JO)
        ZVAR(1) = FLOAT( INUACOUV )
        IFLG(1) = NINT(Z_DONNEES(18,JO))
        IVNM(2) = NVNUMB(59)
        ZPOB(2) = Z_DONNEES(19,JO)
        ZPRL(2) = Z_DONNEES(20,JO)
        ZVAR(2) = Z_DONNEES(21,JO)
        IFLG(2) = ITERMER
        IVNM(3) = NVNUMB(59)
        ZPOB(3) = Z_DONNEES(23,JO)
        ZPRL(3) = Z_DONNEES(24,JO)
        ZVAR(3) = Z_DONNEES(25,JO)

        INBP = 3

!  Saisie des wagons
!  -----------------

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

!  profil de temperatures virtuelles et contenus en eau precipitable

        IF ( LTVQEP ) THEN

! ATTENTION : ne sont saisies que les couches au dessus de 10hPa

          DO JTV=12,15
            ID = 25 + (JTV-1)*3
            IF ( Z_DONNEES(ID+1,JO).NE.RABSI .AND.
     &           Z_DONNEES(ID+2,JO).NE.RABSI .AND.
     &           Z_DONNEES(ID+3,JO).NE.RABSI .AND.
     &           I_CQ_BDM(ID+3,JO).NE.2            ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(67)
              ZPOB(INBP) = Z_DONNEES(ID+2,JO)
              ZPRL(INBP) = Z_DONNEES(ID+1,JO)
              ZVAR(INBP) = Z_DONNEES(ID+3,JO)
              ICQPA      = 3
              ICQCV      = 3
              IF ( I_CQ_BDM(ID+3,JO).NE.NABSI )
     &          ICQPA = I_CQ_BDM(ID+3,JO)
              IF ( I_CQ_BDM(ID+2,JO).NE.NABSI )
     &          ICQCV = I_CQ_BDM(ID+2,JO)
              IFLG(INBP) = 0
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
          ENDDO

!  pour diminuer le volume des fichiers d'obs. cette information non
!  utilisee n'est plus saisie

!         DO JQEP=1,3
!           ID = 70 + (JQEP-1)*3
!           IF ( Z_DONNEES(ID+3,JO).NE.RABSI ) THEN
!             INBP = INBP + 1
!             IVNM(INBP) = NVNUMB(6)
!             ZPOB(INBP) = Z_DONNEES(ID+2,JO)
!             ZPRL(INBP) = Z_DONNEES(ID+1,JO)
!             ZVAR(INBP) = Z_DONNEES(ID+3,JO)
!             ICQPA      = 3
!             ICQCV      = 3
!             IF ( I_CQ_BDM(ID+3,JO).NE.NABSI )
!    &          ICQPA = I_CQ_BDM(ID+3,JO)
!             IF ( I_CQ_BDM(ID+2,JO).NE.NABSI )
!    &          ICQCV = I_CQ_BDM(ID+2,JO)
!             IFLG(INBP) = 0
!             IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
!             IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
!             IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
!           ENDIF
!         ENDDO
        ENDIF

!  profil de temperatures de brillances

        IF ( LHIRS ) THEN
          DO JTB=1,19
            ID = 79 + JTB
            IF ( Z_DONNEES(ID,JO).NE.RABSI ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(50)
              ZPOB(INBP) = FLOAT(JTB)
              ZPRL(INBP) = RABSO
              ZVAR(INBP) = Z_DONNEES(ID,JO)
              ICQPA      = 3
              IF ( I_CQ_BDM(ID,JO).NE.NABSI )
     &          ICQPA = I_CQ_BDM(ID,JO)
              IFLG(INBP) = 0
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
          ENDDO
        ENDIF

        IF ( LMSU ) THEN
          DO JTB=21,24
            ID = 79 + JTB
            IF ( Z_DONNEES(ID,JO).NE.RABSI ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(50)
              ZPOB(INBP) = FLOAT(JTB)
              ZPRL(INBP) = RABSO
              ZVAR(INBP) = Z_DONNEES(ID,JO)
              IF ( I_CQ_BDM(ID,JO).NE.NABSI )
     &          ICQPA = I_CQ_BDM(ID,JO)
              IFLG(INBP) = 0
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
          ENDDO
        ENDIF

        IF ( LSSU ) THEN
          DO JTB=25,27
            ID = 79 + JTB
            IF ( Z_DONNEES(ID,JO).NE.RABSI ) THEN
              INBP = INBP + 1
              IVNM(INBP) = NVNUMB(50)
              ZPOB(INBP) = FLOAT(JTB)
              ZPRL(INBP) = RABSO
              ZVAR(INBP) = Z_DONNEES(ID,JO)
              IF ( I_CQ_BDM(ID,JO).NE.NABSI )
     &          ICQPA = I_CQ_BDM(ID,JO)
              IFLG(INBP) = 0
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQCV,1)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQPA,3)
              IFLG(INBP) = KBITEC(IFLG(INBP),ICQUN,12)
            ENDIF
          ENDDO
        ENDIF

        INLV = INBP
        IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

        IF ( INBP.GT.3 ) THEN
          WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
          KNBMECR = KNBMECR + 1
          KNBWAG  = KNBWAG + 1
        ENDIF

      ENDDO

!-----------------------------------------------------------------------

 300  WRITE (NULOUT,301) I_NB_MESS,IRETOVS,(IRETOVS*100.)/I_NB_MESS,
     &                   IPBLALO,IPBSC1,IPBSC2,IPBCOUV
 301  FORMAT(/,' Nombre total de TOVS extraits   : ',I6,/,
     & ' Nombre de TOVS retenus',10X,': ',I6,'   ( ',F6.2,' % )',//,
     & ' probleme sur lat./lon.          : ',I6,/,
     & ' probleme sur compteur pos. no 1 : ',I6,/,
     & ' probleme sur compteur pos. no 2 : ',I6,/,
     & ' probleme sur couv. nuageuse     : ',I6,/)
C
      WRITE (NULOUT,307)
      WRITE (NULOUT,303) (ICLC(1,J),J=1,3),ICLC(1,0)
      WRITE (NULOUT,304) (ICLC(2,J),J=1,3),ICLC(2,0)
      WRITE (NULOUT,305) (ICLC(3,J),J=1,3),ICLC(3,0)
      WRITE (NULOUT,306)
      WRITE (NULOUT,303) (ILSQ(1,J),J=0,3)
      WRITE (NULOUT,304) (ILSQ(2,J),J=0,3)
      WRITE (NULOUT,305) (ILSQ(3,J),J=0,3)
 303  FORMAT(' satellite 203     ',4(I9,4X))
 304  FORMAT(' satellite 205     ',4(I9,4X))
 305  FORMAT(' autres satellites ',4(I9,4X),//)
 306  FORMAT(/,24X,'terre',9X,'mer',10X,'cote',7X,'pas d''info.',/)
 307  FORMAT(/,' methode d''inversion     couvert     clair    part. c',
     &       'ouvert  pas d''info ',/)

      CLOSE (22)
      CLOSE (24)

!-----------------------------------------------------------------------

      RETURN
      END
# 1 "oulan.f"
      SUBROUTINE OULAN
C
C--------------------------------------------------------------------
C  DK OULAN : constitution des fichiers d'observations pour ARPEGE
C  --------   a partirr de la BDM
C
C  Auteur                : Ph. Caille                  04/01/96
C  Derniere modification :
C--------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 15 "oulan.f"
C
C--------------------------------------------------------------------
C
C  - 1 -  Initialisations generales
C         -------------------------
C
 100  CONTINUE
C
      CALL OULAN_INIT
C
      OPEN (NULOUT,FILE='OULOUTPUT',STATUS='UNKNOWN',FORM='FORMATTED')
C
C--------------------------------------------------------------------
C
C  - 2 -  Lecture des NAMELIST
C         --------------------
C
 200  CONTINUE
C
      CALL OULAN_NAMELIST
C
C--------------------------------------------------------------------
C
C  - 3 -  Extractions
C         -----------
C
 300  CONTINUE
C
      CALL OULAN_EXTRACT
C
C-------------------------------------------------------------------
C
      STOP
      END
# 1 "oulan_carobs.f"
      SUBROUTINE OULAN_CAROBS(KTYPO,CDTYPM,KTYPSTA,KSYSNAV,KPHVOL,
     S                        KSATSB,KTYPINS,KNUACOUV,KMETINV,PLAT,
     S                        KNCMOCH)
C-----------------------------------------------------------------------
C  SP OULAN_CAROBS : initialisation du descripteur du message (NCMOCH)
C  ---------------   en fonction du type de message
C  Auteur        : Ph. Caille                                    11/94
C  Modifications :
C-----------------------------------------------------------------------
C  KTYPSTA :  0  station automatique
C             1  station dotee de personnel
C             2  station mixte, automatique et dotee de personnel
C             3  information manquante
C
C  KSYSNAV :  0  systeme de navigation par inertie
C             1  OMEGA
C             7  donnÅe manquante
C
C  KPHVOL  :  3  niveau de vol, observation de routine
C             4  niveau de vol, observation de maximum de vent
C             5  phase ascendante
C             6  phase descendante
C             7  donnee manquante
C-----------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 30 "oulan_carobs.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 31 "oulan_carobs.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 32 "oulan_carobs.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 33 "oulan_carobs.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 34 "oulan_carobs.f"
C
      CHARACTER   CDTYPM*10,CLABORT*15
C
      CLABORT = 'OULAN_CAROBS   '
      KNCMOCH = 0
C
C
C--------------------------------------------------------------------
C
C  - 1 -  Initialisation du code de message
C         ---------------------------------
C
 100  CONTINUE
C
C
         IF ( CDTYPM.EQ.'SYNOP     ' ) THEN
C
            IF ( KTYPSTA.EQ.0 ) THEN
               KNCMOCH = NATSCD
            ELSE IF ( KTYPSTA.EQ.1 ) THEN
               KNCMOCH = NSRSCD
            ELSE IF ( KTYPSTA.EQ.2 ) THEN
               KNCMOCH = NSRSCD
            ELSE
               KNCMOCH = NSRSCD
            ENDIF
C
         ELSE IF ( CDTYPM.EQ.'SHIP      ' ) THEN
C
            IF ( KTYPSTA.EQ.0 ) THEN
               KNCMOCH = NATSHS
            ELSE IF ( KTYPSTA.EQ.1 ) THEN
               KNCMOCH = NSHSCD
            ELSE IF ( KTYPSTA.EQ.2 ) THEN
               KNCMOCH = NSHSCD
            ELSE
               KNCMOCH = NSHSCD
            ENDIF
C
         ELSE IF ( CDTYPM.EQ.'SYNOR     ' ) THEN
            KNCMOCH = NSYNOR
         ELSE IF ( CDTYPM.EQ.'SPEMET    ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'AIREP     ' ) THEN
            KNCMOCH = NAIRCD
         ELSE IF ( CDTYPM.EQ.'AMDAR     ' ) THEN
            KNCMOCH = NAMDAR
         ELSE IF ( CDTYPM.EQ.'ACAR      ' ) THEN
            KNCMOCH = NACARS
         ELSE IF ( CDTYPM.EQ.'SATOB     ' ) THEN
            KNCMOCH = NSTBCD
         ELSE IF ( CDTYPM.EQ.'SATGEO    ' ) THEN
            KNCMOCH = NSTBCD
         ELSE IF ( CDTYPM.EQ.'BUOY      ' ) THEN
            KNCMOCH = NDRBCD
         ELSE IF ( CDTYPM.EQ.'BATHY     ' ) THEN
            KNCMOCH = NBATHY
         ELSE IF ( CDTYPM.EQ.'TESAC     ' ) THEN
            KNCMOCH = NTESAC
         ELSE IF ( CDTYPM.EQ.'PSEUTEMP  ' ) THEN
            KNCMOCH = NSIMTE
         ELSE IF ( CDTYPM.EQ.'TEMP      ' ) THEN
            KNCMOCH = NLDTCD
         ELSE IF ( CDTYPM.EQ.'TEMPSHIP  ' ) THEN
            KNCMOCH = NSHTCD
         ELSE IF ( CDTYPM.EQ.'TEMPDROP  ' ) THEN
            KNCMOCH = NTDROP
         ELSE IF ( CDTYPM.EQ.'TEMPMOBIL ' ) THEN
            KNCMOCH = NMBTMP
         ELSE IF ( CDTYPM.EQ.'PILOT     ' ) THEN
            KNCMOCH = NLDPCD
         ELSE IF ( CDTYPM.EQ.'PILOTSHIP ' ) THEN
            KNCMOCH = NSHPCD
         ELSE IF ( CDTYPM.EQ.'PILOTMOBIL' ) THEN
            KNCMOCH = 132
         ELSE IF ( CDTYPM.EQ.'SATEM     ' ) THEN
            KNCMOCH = NSTMCD
         ELSE IF ( CDTYPM.EQ.'TOVS120   ' ) THEN
            KNCMOCH = NGTHR1
         ELSE IF ( CDTYPM.EQ.'RADIANCE  ' ) THEN
            KNCMOCH = NRARA1
         ELSE IF ( CDTYPM.EQ.'WAVEOB    ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'TRACKOB   ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'METAR     ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'TAF       ' ) THEN
            KNCMOCH = NABSI
         ELSE IF ( CDTYPM.EQ.'ERS1UWI   ' ) THEN
            KNCMOCH = NSCAT1
         ELSE
            KNCMOCH = NABSI
         ENDIF
C
C
C--------------------------------------------------------------------
C
C  - 2 -  Initialisation du type d'instrument
C         -----------------------------------
C
 200  CONTINUE
C
         IF ( KTYPO.EQ.NSYNOP .OR. KTYPO.EQ.NDRIBU .OR.
     S        KTYPO.EQ.NTEMP  .OR. KTYPO.EQ.NPILOT      ) THEN
            KNCMOCH = KNCMOCH + KTYPSTA*1000
         ELSE IF ( KTYPO.EQ.NAIREP ) THEN
            KNCMOCH = KNCMOCH + KSYSNAV*1000 + KPHVOL*10000
         ELSE IF ( KTYPO.EQ.NSATOB ) THEN
            KNCMOCH = KNCMOCH + KSATSB*1000
         ELSE IF ( KTYPO.EQ.NSATEM ) THEN
            KNCMOCH = KNCMOCH + KTYPINS*1000
         ENDIF
C
C
C--------------------------------------------------------------------
C
C  - 3 -  Initialisation de la technique d'inversion
C         ------------------------------------------
C
 300  CONTINUE
C
         IF ( KTYPO.EQ.NSATOB ) THEN
            KNCMOCH = KNCMOCH + KMETINV*100000
         ELSE IF ( KTYPO.EQ.NSATEM ) THEN
            KNCMOCH = KNCMOCH + KNUACOUV*100000 + KMETINV*1000000
         ENDIF
C
C
C--------------------------------------------------------------------
C
C  - 4 -  Initialisation de la zone gÅographique
C         --------------------------------------
C
 400  CONTINUE
C
         IF ( PLAT.LE.90. .AND. PLAT.GT.20. ) THEN
            KNCMOCH = KNCMOCH + 10000000
         ELSE IF ( PLAT.LE.20. .AND. PLAT.GT.-20. ) THEN
            KNCMOCH = KNCMOCH + 20000000
         ELSE IF ( PLAT.LE.-20. .AND. PLAT.GE.-90. ) THEN
            KNCMOCH = KNCMOCH + 30000000
         ENDIF
C
C
C-----------------------------------------------------------------------
C
      RETURN
      END
# 1 "oulan_erreur.f"
      SUBROUTINE OULAN_ERREUR( CPLANTE )
C-----------------------------------------------------------------------
C  SP OULAN_ERREUR : fin d'execution sur erreur
C  ---------------
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 9 "oulan_erreur.f"
C-----------------------------------------------------------------------
      CHARACTER   CPLANTE*15
C
      WRITE (NULOUT,101) CPLANTE
 101  FORMAT(//,' Fin d''execution sur erreur dans le sous-programme ',
     S       A15,//)
C
C-----------------------------------------------------------------------
C
      STOP
      END
# 1 "oulan_extract.f"
      SUBROUTINE OULAN_EXTRACT
!-----------------------------------------------------------------------
!  SP OULAN_EXTRACT : extractions successives, par types de messages
!  ----------------
!  Auteur        : Ph. Caille                                    11/94
!  Modifications :
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)


# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 11 "oulan_extract.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 12 "oulan_extract.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 13 "oulan_extract.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 14 "oulan_extract.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 15 "oulan_extract.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 16 "oulan_extract.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 17 "oulan_extract.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 18 "oulan_extract.f"

      CHARACTER   CLABORT*15,CLTYPM*10,CLNOEC(34)*5,CLMES(22)*12
      INTEGER     IPLEIN(22)

      CLABORT = 'OULAN_EXTRACT  '

      INBOBS        = 0
      INBSYNOP      = 0
      INBSYNOPA     = 0
      INBSHIP       = 0
      INBSYNOR      = 0
      INBAIREP      = 0
      INBAMDAR      = 0
      INBACAR       = 0
      INBSATOB      = 0
      INBSATGEO     = 0
      INBBUOY       = 0
      INBBATHY      = 0
      INBTESAC      = 0
      INBTEMP       = 0
      INBTEMPSHIP   = 0
      INBTEMPDROP   = 0
      INBTEMPMOBIL  = 0
      INBPILOT      = 0
      INBPILOTSHIP  = 0
      INBPILOTMOBIL = 0
      INBSATEM      = 0
      INBTOVS120    = 0
      INBERS1UWI    = 0
      IINBERS1      = 0

      INBWAG        = 0

      INEWACAR      = -1

      ZLATNAUS      = -50.
      ZLATSAUS      = -10.
      ZLONOAUS      = 110.
      ZLONEAUS      = 160.

      DO J=1,34
        CLNOEC(J) = '     '
      ENDDO
      DO J=1,22
        IPLEIN(J) = 0
      ENDDO

      CLMES( 1) = ' SYNOP      '
      CLMES( 2) = ' SYNOP aust.'
      CLMES( 3) = ' SHIP       '
      CLMES( 4) = ' TEMP       '
      CLMES( 5) = ' TEMPSHIP   '
      CLMES( 6) = ' PILOT      '
      CLMES( 7) = ' AIREP      '
      CLMES( 8) = ' AMDAR      '
      CLMES( 9) = ' BUOY       '
      CLMES(10) = ' SATOB      '
      CLMES(11) = ' SATEM      '
      CLMES(12) = ' BATHY      '
      CLMES(13) = ' TESAC      '
      CLMES(14) = ' SYNOR      '
      CLMES(15) = ' ACAR       '
      CLMES(16) = ' TEMPDROP   '
      CLMES(17) = ' TEMPMOBIL  '
      CLMES(18) = ' PILOTMOBIL '
      CLMES(19) = ' PILOTSHIP  '
      CLMES(20) = ' TOVS120    '
      CLMES(21) = ' SATGEO     '
      CLMES(22) = ' ERS1UWI    '

!-----------------------------------------------------------------------

!  Extractions, zone par zone
!  --------------------------

 100  CONTINUE

      IF ( NINIT.EQ.0 ) THEN
        OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',STATUS='UNKNOWN')
        WRITE (NULOBI,*) NDATE,NRESO
        CLOSE (NULOBI)
      ENDIF

         DO 102 JZ=1,3

            IF ( JZ.EQ.1 .AND. LZONEA ) THEN
               ZLATN = ALANZA
               ZLATS = ALASZA
               ZLONO = ALOOZA
               ZLONE = ALOEZA
            ELSE IF ( JZ.EQ.2 .AND. LZONEB ) THEN
               ZLATN = ALANZB
               ZLATS = ALASZB
               ZLONO = ALOOZB
               ZLONE = ALOEZB
            ELSE IF ( JZ.EQ.3 .AND. LZONEC ) THEN
               ZLATN = ALANZC
               ZLATS = ALASZC
               ZLONO = ALOOZC
               ZLONE = ALOEZC
            ELSE
               GOTO 102
            ENDIF

            IF ( ZLATN.GT.90. .OR. ZLATS.LT.-90. .OR.
     S           ZLONO.GT.ZLONE                       ) THEN
               WRITE (NULOUT,101) ZLATN,ZLONO,ZLATS,ZLONE
 101           FORMAT(//,' A T T E N T I O N :  les latitudes doivent',
     S                ' etre comprises entre -90. et +90. ',/,' -----',
     S                '------------    les longitudes doivent etre co',
     S                'mprises entre -180. et 180. ',//,' vous avez d',
     S                'emande :  latitude nord : ',F7.2,'       longi',
     S                'tude ouest : ',F7.2,/,'                      l',
     S                'atitude sud  : ',F7.2,'       longitude est   ',
     S                ': ',F7.2,//,' veuillez corriger ces valeurs er',
     S                'ronees ',//)
               STOP
            ENDIF

         ISY1 = 0
         ISY2 = 0

            IF ( ZLATN.GT.ZLATNAUS ) THEN
               ISY1 = 1

                  IF ( ZLATS.GT.ZLATNAUS .OR.
     &                 ( ZLONE.LT.ZLONOAUS.OR.ZLONO.GT.ZLONEAUS ) ) THEN
                     ISY2 = 0
                  ELSE
                     ISY2 = 1
                  ENDIF

            ELSE IF ( ZLATN.LT.ZLATSAUS ) THEN
               ISY1 = 1
               ISY2 = 0
            ELSE

                  IF ( ZLONO.LT.ZLONOAUS .OR. ZLONE.GT.ZLONEAUS ) THEN
                     ISY1 = 1

                        IF ( ZLONE.LT.ZLONOAUS .OR.
     &                       ZLONO.GT.ZLONEAUS      ) THEN
                           ISY2 = 0
                        ELSE
                           ISY2 = 1
                        ENDIF

                  ELSE
                     ISY1 = 0
                     ISY2 = 1
                  ENDIF

            ENDIF

!  Extraction des SYNOP

            IF ( LSYNOP .AND. NBSYNOP.GT.0 ) THEN
               CLTYPM = 'SYNOP     '

                  IF ( ISY1.EQ.1 ) THEN
                     IF ( NINIT.EQ.0 )
     &                 OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                       ACCESS='APPEND',STATUS='UNKNOWN')
                     IAUST = 0
                     CALL EXT_SYNOP(NBSYNOP,INBSYNOP,CLTYPM,INBWAG,
     &                  IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(1))
                     IF ( INBSYNOP.GT.0 ) INBOBS = INBOBS + INBSYNOP
                     IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
                  ENDIF

                  IF ( ISY2.EQ.1 ) THEN
                     IF ( NINIT.EQ.0 )
     &                 OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                       ACCESS='APPEND',STATUS='UNKNOWN')
                     IAUST = 1
                     CALL EXT_SYNOP(NBSYNOP,INBSYNOPA,CLTYPM,INBWAG,
     &                  IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(2))

                        IF ( INBSYNOPA.GT.0 ) THEN
                           INBOBS = INBOBS + INBSYNOPA
                           INBSYNOP = INBSYNOP + INBSYNOPA
                        ENDIF

                     IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
                  ENDIF

            ENDIF

!  Extraction des SHIP

            IF ( LSHIP .AND. NBSHIP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SHIP      '
               IAUST = 0
               CALL EXT_SYNOP(NBSHIP,INBSHIP,CLTYPM,INBWAG,
     &            IAUST,ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(3))
               IF ( INBSHIP.GT.0 ) INBOBS = INBOBS + INBSHIP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMP

            IF ( LTEMP .AND. NBTEMP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMP      '
               CALL EXT_TEMP(NBTEMP,INBTEMP,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(4))
               IF ( INBTEMP.GT.0 ) INBOBS = INBOBS + INBTEMP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMPSHIP

            IF ( LTEMPSHIP .AND. NBTEMPSHIP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPSHIP  '
               CALL EXT_TEMP(NBTEMPSHIP,INBTEMPSHIP,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(5))
               IF ( INBTEMPSHIP.GT.0 ) INBOBS = INBOBS + INBTEMPSHIP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des PILOT

            IF ( LPILOT .AND. NBPILOT.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PILOT     '
               CALL EXT_PILOT(NBPILOT,INBPILOT,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(6))
               IF ( INBPILOT.GT.0 ) INBOBS = INBOBS + INBPILOT
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des AIREP

            IF ( LAIREP .AND. NBAIREP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AIREP     '
               CALL EXT_AIREP(NBAIREP,INBAIREP,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(7))
               IF ( INBAIREP.GT.0 ) INBOBS = INBOBS + INBAIREP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des AMDAR

            IF ( LAMDAR .AND. NBAMDAR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'AMDAR     '
               CALL EXT_AIREP(NBAMDAR,INBAMDAR,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(8))
               IF ( INBAMDAR.GT.0 ) INBOBS = INBOBS + INBAMDAR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des BUOY

            IF ( LBUOY .AND. NBBUOY.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'BUOY      '
               CALL EXT_BUOY(NBBUOY,INBBUOY,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(9))
               IF ( INBBUOY.GT.0 ) INBOBS = INBOBS + INBBUOY
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SATOB

            IF ( LSATOB .AND. NBSATOB.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SATOB     '
               CALL EXT_SATOB(NBSATOB,INBSATOB,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(10))
               IF ( INBSATOB.GT.0 ) INBOBS = INBOBS + INBSATOB
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SATGEO

            IF ( LSATGEO .AND. NBSATGEO.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SATGEO    '
               CALL EXT_SATGEO(NBSATGEO,INBSATGEO,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(21))
               IF ( INBSATGEO.GT.0 ) INBOBS = INBOBS + INBSATGEO
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SATEM

            IF ( LSATEM .AND. NBSATEM.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SATEM     '
               CALL EXT_SATEM(NBSATEM,INBSATEM,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(11))
               IF ( INBSATEM.GT.0 ) INBOBS = INBOBS + INBSATEM
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des SYNOR

            IF ( LSYNOR .AND. NBSYNOR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'SYNOR     '
               CALL EXT_SYNOR(NBSYNOR,INBSYNOR,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(14))
               IF ( INBSYNOR.GT.0 ) INBOBS = INBOBS + INBSYNOR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des ACAR

            IF ( LACAR .AND. NBACAR.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'ACAR      '
               CALL EXT_ACAR(NBACAR,INBACAR,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(15))
               IF ( INBACAR.GT.0 ) INBOBS = INBOBS + INBACAR
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMPDROP

            IF ( LTEMPDROP .AND. NBTEMPDROP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPDROP  '
               CALL EXT_TEMP(NBTEMPDROP,INBTEMPDROP,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(16))
               IF ( INBTEMPDROP.GT.0 ) INBOBS = INBOBS + INBTEMPDROP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TEMPMOBIL

            IF ( LTEMPMOBIL .AND. NBTEMPMOBIL.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TEMPMOBIL '
               CALL EXT_TEMP(NBTEMPMOBIL,INBTEMPMOBIL,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(17))
               IF ( INBTEMPMOBIL.GT.0 ) INBOBS = INBOBS + INBTEMPMOBIL
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des PILOTMOBIL

            IF ( LPILOTMOBIL .AND. NBPILOTMOBIL.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PILOTMOBIL'
               CALL EXT_PILOT(NBPILOTMOBIL,INBPILOTMOBIL,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(18))
               IF ( INBPILOTMOBIL.GT.0 ) INBOBS = INBOBS + INBPILOTMOBIL
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des PILOTSHIP

            IF ( LPILOTSHIP .AND. NBPILOTSHIP.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'PILOTSHIP '
               CALL EXT_PILOT(NBPILOTSHIP,INBPILOTSHIP,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(19))
               IF ( INBPILOTSHIP.GT.0 ) INBOBS = INBOBS + INBPILOTSHIP
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TOVS

            IF ( LTOVS120 .AND. NBTOVS120.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TOVS120   '
               CALL EXT_TOVS(NBTOVS120,INBTOVS120,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(20))
               IF ( INBTOVS120.GT.0 ) INBOBS = INBOBS + INBTOVS120
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des donnees diffusiometriques

            IF ( LERS1UWI .AND. NBERS1UWI.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM     = 'ERS1UWI   '
               IINBERS1   = (NBERS1UWI-1)/361 + 1
               INBERS1UWI = NBERS1UWI
               CALL EXT_ERS1(IINBERS1,INBERS1UWI,CLTYPM,INBWAG,
     &                       ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(22))
               IF ( INBERS1UWI.GT.0 ) INBOBS = INBOBS + INBERS1UWI
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des BATHY

            IF ( LBATHY .AND. NBBATHY.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'BATHY     '
               ILON   = 350
               CALL EXT_BATHY(ILON,NBBATHY,INBBATHY,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(12))
               IF ( INBBATHY.GT.0 ) INBOBS = INBOBS + INBBATHY
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

!  Extraction des TESAC

            IF ( LTESAC .AND. NBTESAC.GT.0 ) THEN
               IF ( NINIT.EQ.0 )
     &           OPEN (NULOBI,FILE='OBSOUL',FORM='FORMATTED',
     &                 ACCESS='APPEND',STATUS='UNKNOWN')
               CLTYPM = 'TESAC     '
               ILON   = 550
               CALL EXT_BATHY(ILON,NBTESAC,INBTESAC,CLTYPM,INBWAG,
     &                        ZLATN,ZLATS,ZLONO,ZLONE,IPLEIN(13))
               IF ( INBTESAC.GT.0 ) INBOBS = INBOBS + INBTESAC
               IF ( NINIT.EQ.0 ) CLOSE (NULOBI)
            ENDIF

 102     CONTINUE

      IF ( NINIT.EQ.0 ) CLOSE (NULOBI)

!-----------------------------------------------------------------------

!  Impressions
!  -----------

 200  CONTINUE

      IF ( LSYNOP      ) WRITE (CLNOEC( 1),'(I5)') INBSYNOP
      IF ( LSHIP       ) WRITE (CLNOEC( 2),'(I5)') INBSHIP
      IF ( LSYNOR      ) WRITE (CLNOEC( 3),'(I5)') INBSYNOR
      IF ( LSYNOP.OR.LSHIP.OR.LSYNOR )
     &   WRITE (CLNOEC( 4),'(I5)') INBSYNOP + INBSHIP + INBSYNOR
      IF ( LAIREP      ) WRITE (CLNOEC( 5),'(I5)') INBAIREP
      IF ( LAMDAR      ) WRITE (CLNOEC( 6),'(I5)') INBAMDAR
      IF ( LACAR       ) WRITE (CLNOEC( 7),'(I5)') INBACAR
      IF ( LAIREP.OR.LAMDAR.OR.LACAR )
     &   WRITE (CLNOEC( 8),'(I5)') INBAIREP + INBAMDAR + INBACAR
      IF ( LSATOB      ) WRITE (CLNOEC( 9),'(I5)') INBSATOB
      IF ( LSATGEO     ) WRITE (CLNOEC(10),'(I5)') INBSATGEO
      IF ( LSATOB.OR.LSATGEO )
     &   WRITE (CLNOEC(11),'(I5)') INBSATOB + INBSATGEO
      IF ( LBUOY       ) WRITE (CLNOEC(12),'(I5)') INBBUOY
      IF ( LBATHY      ) WRITE (CLNOEC(13),'(I5)') INBBATHY
      IF ( LTESAC      ) WRITE (CLNOEC(14),'(I5)') INBTESAC
      IF ( LBUOY.OR.LBATHY.OR.LTESAC )
     &   WRITE (CLNOEC(15),'(I5)') INBBUOY + INBBATHY + INBTESAC
      IF ( LTEMP       ) WRITE (CLNOEC(16),'(I5)') INBTEMP
      IF ( LTEMPSHIP   ) WRITE (CLNOEC(17),'(I5)') INBTEMPSHIP
      IF ( LTEMPMOBIL  ) WRITE (CLNOEC(18),'(I5)') INBTEMPMOBIL
      IF ( LTEMPDROP   ) WRITE (CLNOEC(19),'(I5)') INBTEMPDROP
      IF ( LTEMP.OR.LTEMPSHIP.OR.LTEMPMOBIL.OR.LTEMPDROP )
     &   WRITE (CLNOEC(20),'(I5)') INBTEMP + INBTEMPSHIP +
     &                             INBTEMPMOBIL + INBTEMPDROP
      IF ( LPILOT      ) WRITE (CLNOEC(21),'(I5)') INBPILOT
      IF ( LPILOTSHIP  ) WRITE (CLNOEC(22),'(I5)') INBPILOTSHIP
      IF ( LPILOTMOBIL ) WRITE (CLNOEC(23),'(I5)') INBPILOTMOBIL
      IF ( LPILOT.OR.LPILOTSHIP.OR.LPILOTMOBIL )
     &   WRITE (CLNOEC(24),'(I5)') INBPILOT+INBPILOTSHIP+INBPILOTMOBIL
      IF ( LSATEM      ) WRITE (CLNOEC(25),'(I5)') INBSATEM
      IF ( LTOVS120    ) WRITE (CLNOEC(26),'(I5)') INBTOVS120
      IF ( LSATEM.OR.LTOVS120 )
     &   WRITE (CLNOEC(27),'(I5)') INBSATEM + INBTOVS120
      IF ( LERS1UWI    ) WRITE (CLNOEC(28),'(I5)') INBERS1UWI
      CLNOEC(29) = CLNOEC(28)
      IF ( INBOBS.GE.0 ) WRITE (CLNOEC(30),'(I5)') INBOBS

      WRITE (NULOUT,302)
      DO J=1,22
         IF ( IPLEIN(J).NE.0 ) WRITE (NULOUT,303) IPLEIN(J),CLMES(J)
      ENDDO
      WRITE (NULOUT,302)
      WRITE (NULOUT,301) (CLNOEC(J),J=1,30)

!-----------------------------------------------------------------------

!  Formats
!  -------

 300  CONTINUE

 301  FORMAT(/,5X,'Nombres de messages extraits',48X,'total cat.',//,
     &  ' SYNOP      : ',A5,'  SHIP',8X,': ',A5,'  SYNOR      : ',A5,
     &  24X,A5,/,' AIREP      : ',A5,'  AMDAR       : ',A5,'  ACAR   ',
     &  '    : ',A5,24X,A5,/,' SATOB      : ',A5,'  SATGEO      : ',A5,
     &  44X,A5,/,' BUOY',7X,': ',A5,'  BATHY       : ',A5,'  TESAC   ',
     &  '   : ',A5,24X,A5,/,' TEMP       : ',A5,'  TEMPSHIP    : ',A5,
     &  '  TEMPMOBIL  : ',A5,'  TEMPDROP   : ',A5,4X,A5,/,' PILOT    ',
     &  '  : ',A5,'  PILOTSHIP   : ',A5,'  PILOTMOBIL : ',A5,24X,A5,/,
     &  ' SATEM      : ',A5,'  TOVS120     : ',A5,44X,A5,/,' ERS1UWI ',
     &  '   : ',A5,65X,A5,/,/,' nombre total d''observations transfer',
     &  'ees : ',A5,/)
 302  FORMAT(/)
 303  FORMAT(' ATTENTION : le nombre de messages demandes (',I5,') ',
     &       'est atteint pour la categorie',A12)

!-----------------------------------------------------------------------

      RETURN
      END
# 1 "oulan_four.f"
      SUBROUTINE OULAN_FOUR(KANNEE,KMOIS,KJOUR,KHEURE,KHHMNM1,KHHMNP1,
     S                      KHHMNM2,KHHMNP2,CDDATDEB,CDDATFIN)
C-----------------------------------------------------------------------
C  SP OULAN_FOUR : calcul des fourchettes temporelles
C  -------------
C  Auteur        : Ph. Caille                                    11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER   CDDATDEB(3)*14,CDDATFIN(3)*14
      INTEGER     IDJM(0:12),IMAV(12)
C
      IDJM( 0) = 31
      IDJM( 1) = 31
      IDJM( 2) = 28
      IDJM( 3) = 31
      IDJM( 4) = 30
      IDJM( 5) = 31
      IDJM( 6) = 30
      IDJM( 7) = 31
      IDJM( 8) = 31
      IDJM( 9) = 30
      IDJM(10) = 31
      IDJM(11) = 30
      IDJM(12) = 31
      IF ( MOD( KANNEE , 4 ).EQ.0 ) IDJM(2) = 29
C
      IMAV( 1) = 12
      IMAV( 2) =  1
      IMAV( 3) =  2
      IMAV( 4) =  3
      IMAV( 5) =  4
      IMAV( 6) =  5
      IMAV( 7) =  6
      IMAV( 8) =  7
      IMAV( 9) =  8
      IMAV(10) =  9
      IMAV(11) = 10
      IMAV(12) = 11
C
      IHEURE   = KHEURE * 60
C
C  Recherche de CDDATDEB(1)
C  ------------------------
C
      IHHMN1   = (KHHMNM1/100)*60 + MOD( KHHMNM1 , 100 )
      IFOURHM1 = IHEURE - IHHMN1
C
         IF ( IFOURHM1.GE.0 ) THEN
            IAA = KANNEE
            IMM = KMOIS
            IJJ = KJOUR
            IHH = IFOURHM1 / 60
            IMN = IFOURHM1 - IHH*60
         ELSE
            IHH = ( 1440 + IFOURHM1 ) / 60
            IMN = 60 - MOD( IABS(IFOURHM1) , 60 )
            IF ( IMN.EQ.60 ) IMN = 0
C
                IF ( KJOUR.GT.1 ) THEN
                  IAA = KANNEE
                  IMM = KMOIS
                  IJJ = KJOUR - 1
               ELSE
C
                     IF ( KMOIS.EQ.1 ) THEN
                        IAA = KANNEE - 1
                     ELSE
                        IAA = KANNEE
                     ENDIF
C
                  IMM = IMAV(KMOIS)
                  IJJ = IDJM(IMM)
               ENDIF
C
         ENDIF
C
      WRITE (CDDATDEB(1)(1:4),'(I4)') IAA
      WRITE (CDDATDEB(1)(5:6),'(I2.2)') IMM
      WRITE (CDDATDEB(1)(7:8),'(I2.2)') IJJ
      WRITE (CDDATDEB(1)(9:10),'(I2.2)') IHH
      WRITE (CDDATDEB(1)(11:12),'(I2.2)') IMN
      CDDATDEB(1)(13:14) = '00'
C
C  Recherche de CDDATDEB(2)
C  ------------------------
C
      IHHMN2   = (KHHMNM2/100)*60 + MOD( KHHMNM2 , 100 )
      IFOURHM2 = IHEURE - IHHMN2
C
         IF ( IFOURHM2.GE.0 ) THEN
            IAA = KANNEE
            IMM = KMOIS
            IJJ = KJOUR
            IHH = IFOURHM2 / 60
            IMN = IFOURHM2 - IHH*60
         ELSE
            IHH = ( 1440 + IFOURHM2 ) / 60
            IMN = 60 - MOD( IABS(IFOURHM2) , 60 )
            IF ( IMN.EQ.60 ) IMN = 0
C
                IF ( KJOUR.GT.1 ) THEN
                  IAA = KANNEE
                  IMM = KMOIS
                  IJJ = KJOUR - 1
               ELSE
C
                     IF ( KMOIS.EQ.1 ) THEN
                        IAA = KANNEE - 1
                     ELSE
                        IAA = KANNEE
                     ENDIF
C
                  IMM = IMAV(KMOIS)
                  IJJ = IDJM(IMM)
               ENDIF
C
         ENDIF
C
      WRITE (CDDATDEB(2)(1:4),'(I4)') IAA
      WRITE (CDDATDEB(2)(5:6),'(I2.2)') IMM
      WRITE (CDDATDEB(2)(7:8),'(I2.2)') IJJ
      WRITE (CDDATDEB(2)(9:10),'(I2.2)') IHH
      WRITE (CDDATDEB(2)(11:12),'(I2.2)') IMN
      CDDATDEB(2)(13:14) = '00'
C
C  Recherche de CDDATDEB(3)
C  ------------------------
C
      IHHMN3   = (KHHMNM1/100+1)*60 + MOD( KHHMNM1 , 100 )
      IFOURHM3 = IHEURE - IHHMN3
C
         IF ( IFOURHM3.GE.0 ) THEN
            IAA = KANNEE
            IMM = KMOIS
            IJJ = KJOUR
            IHH = IFOURHM3 / 60
            IMN = IFOURHM3 - IHH*60
         ELSE
            IHH = ( 1440 + IFOURHM3 ) / 60
            IMN = 60 - MOD( IABS(IFOURHM3) , 60 )
            IF ( IMN.EQ.60 ) IMN = 0
C
                IF ( KJOUR.GT.1 ) THEN
                  IAA = KANNEE
                  IMM = KMOIS
                  IJJ = KJOUR - 1
               ELSE
C
                     IF ( KMOIS.EQ.1 ) THEN
                        IAA = KANNEE - 1
                     ELSE
                        IAA = KANNEE
                     ENDIF
C
                  IMM = IMAV(KMOIS)
                  IJJ = IDJM(IMM)
               ENDIF
C
         ENDIF
C
      WRITE (CDDATDEB(3)(1:4),'(I4)') IAA
      WRITE (CDDATDEB(3)(5:6),'(I2.2)') IMM
      WRITE (CDDATDEB(3)(7:8),'(I2.2)') IJJ
      WRITE (CDDATDEB(3)(9:10),'(I2.2)') IHH
      WRITE (CDDATDEB(3)(11:12),'(I2.2)') IMN
      CDDATDEB(3)(13:14) = '00'
C
C  Recherche de CDDATFIN(1)
C  ------------------------
C
      IHHMN1   = (KHHMNP1/100)*60 + MOD( KHHMNP1 , 100 )
      IFOURHP1 = IHEURE + IHHMN1
C
         IF ( IFOURHP1.LE.1439 ) THEN
            IAA = KANNEE
            IMM = KMOIS
            IJJ = KJOUR
            IHH = IFOURHP1 / 60
            IMN = IFOURHP1 - IHH*60
         ELSE
            IHH = ( IFOURHP1 - 1440 ) / 60
            IMN = IFOURHP1 - (IFOURHP1/60)*60
C
                IF ( KJOUR.LT.IDJM(KMOIS) ) THEN
                  IAA = KANNEE
                  IMM = KMOIS
                  IJJ = KJOUR + 1
               ELSE
C
                     IF ( KMOIS.EQ.12 ) THEN
                        IAA = KANNEE + 1
                     ELSE
                        IAA = KANNEE
                     ENDIF
C
                  IMM = MOD( KMOIS , 12 ) + 1
                  IJJ = 1
               ENDIF
C
         ENDIF
C
      WRITE (CDDATFIN(1)(1:4),'(I4)') IAA
      WRITE (CDDATFIN(1)(5:6),'(I2.2)') IMM
      WRITE (CDDATFIN(1)(7:8),'(I2.2)') IJJ
      WRITE (CDDATFIN(1)(9:10),'(I2.2)') IHH
      WRITE (CDDATFIN(1)(11:12),'(I2.2)') IMN
      CDDATFIN(1)(13:14) = '00'
C
C  Recherche de CDDATFIN(2)
C  ------------------------
C
      IHHMN2   = (KHHMNP2/100)*60 + MOD( KHHMNP2 , 100 )
      IFOURHP2 = IHEURE + IHHMN2
C
         IF ( IFOURHP2.LE.1439 ) THEN
            IAA = KANNEE
            IMM = KMOIS
            IJJ = KJOUR
            IHH = IFOURHP2 / 60
            IMN = IFOURHP2 - IHH*60
         ELSE
            IHH = ( IFOURHP2 - 1440 ) / 60
            IMN = IFOURHP2 - (IFOURHP2/60)*60
C
                IF ( KJOUR.LT.IDJM(KMOIS) ) THEN
                  IAA = KANNEE
                  IMM = KMOIS
                  IJJ = KJOUR + 1
               ELSE
C
                     IF ( KMOIS.EQ.12 ) THEN
                        IAA = KANNEE + 1
                     ELSE
                        IAA = KANNEE
                     ENDIF
C
                  IMM = MOD( KMOIS , 12 ) + 1
                  IJJ = 1
               ENDIF
C
         ENDIF
C
      WRITE (CDDATFIN(2)(1:4),'(I4)') IAA
      WRITE (CDDATFIN(2)(5:6),'(I2.2)') IMM
      WRITE (CDDATFIN(2)(7:8),'(I2.2)') IJJ
      WRITE (CDDATFIN(2)(9:10),'(I2.2)') IHH
      WRITE (CDDATFIN(2)(11:12),'(I2.2)') IMN
      CDDATFIN(2)(13:14) = '00'
C
C  Recherche de CDDATFIN(3)
C  ------------------------
C
      IHHMN3   = (KHHMNP1/100+1)*60 + MOD( KHHMNP1 , 100 )
      IFOURHP3 = IHEURE + IHHMN3
C
         IF ( IFOURHP3.LE.1439 ) THEN
            IAA = KANNEE
            IMM = KMOIS
            IJJ = KJOUR
            IHH = IFOURHP3 / 60
            IMN = IFOURHP3 - IHH*60
         ELSE
            IHH = ( IFOURHP3 - 1440 ) / 60
            IMN = IFOURHP3 - (IFOURHP3/60)*60
C
                IF ( KJOUR.LT.IDJM(KMOIS) ) THEN
                  IAA = KANNEE
                  IMM = KMOIS
                  IJJ = KJOUR + 1
               ELSE
C
                     IF ( KMOIS.EQ.12 ) THEN
                        IAA = KANNEE + 1
                     ELSE
                        IAA = KANNEE
                     ENDIF
C
                  IMM = MOD( KMOIS , 12 ) + 1
                  IJJ = 1
               ENDIF
C
         ENDIF
C
      WRITE (CDDATFIN(3)(1:4),'(I4)') IAA
      WRITE (CDDATFIN(3)(5:6),'(I2.2)') IMM
      WRITE (CDDATFIN(3)(7:8),'(I2.2)') IJJ
      WRITE (CDDATFIN(3)(9:10),'(I2.2)') IHH
      WRITE (CDDATFIN(3)(11:12),'(I2.2)') IMN
      CDDATFIN(3)(13:14) = '00'
C
C
C-----------------------------------------------------------------------
C
      RETURN
      END
# 1 "oulan_init.f"
      SUBROUTINE OULAN_INIT
C
C-------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
      IMPLICIT LOGICAL(L)
C

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 11 "oulan_init.f"

# 1 "yomddrp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMDDRP  : comdeck des pointeurs relatifs aux articles d'informations
C  ----------    generales
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMDDR1I / NLENCD1,NLEND1I,NLEND1C,NLEND1R,
     S                    NCD1LN,NCD1IS,NCD1TF,NCD1TS,NCD1IL,NCD1LFS,
     S                    NCD1LSS,NCD1NL,NCD1CT,NCD1CD,NCD1OT,NCD1OD,
     S                    NCD1NS,NCD1OP,NCD1NPU,NCD1NUP,NCD1AD,NCD1ND,
     S                    NCD1DR,NCD1LD,NCD1MR,NCD1RM,NCD1NF,NCD1SQ,
     S                    NCD1TM,NCD1MOT,NCD1TO,NCD1NSY,NCD1NAI,NCD1NSA,
     S                    NCD1NDB,NCD1NTE,NCD1NPI,NCD1NSM,NCD1NT,
     S                    NCD1NPA,NCD1NSC,NCD1NRR,NCD1NAL,NCD1TVA,
     S                    NCD1CON,NCD1NST,NCD1NC,NCD1BLB,NCD11DL,
     S                    NCD11DV,NCD11DS,NCD1MPF,NCD1MSV,NCD1MLV,
     S                    NCD1MUV
C
      COMMON / YOMDDR1C / NCD1PV1,NCD1PV2,NCD1PV3,NCD1PV4,NCD1PV5,
     S                    NCD1PV6,NCD1PV7,NCD1PV8,NCD1EN1,NCD1EN2,
     S                    NCD1EN3,NCD1EN4,NCD1EN5,NCD1EN6,NCD1EN7,
     S                    NCD1EN8,NCD1EN9,NCD1EN10,NCD1EN11,NCD1EN12,
     S                    NCD1EN13,NCD1EN14,NCD1EN15,NCD1EN16,NCD1VAT
C
      COMMON / YOMDDR2I / NLENCD2,NLEND2I,NLEND2C,NLEND2R,
     S                    NCD2LN,NCD2NI,NCD2T1,NCD2T2,NCD2IL,NCD2LFS,
     S                    NCD2LSS,NCD2LND,NCD2TL,NCD2TY,NCD2TM,
     S                    NCD2SAI1,NCD2SAT1,NCD2SAI2,NCD2SAT2,NCD2SAI3,
     S                    NCD2SAT3,NCD2SAI4,NCD2SAT4,NCD2SAI5,NCD2SAT5,
     S                    NCD2SAI6,NCD2SAT6,NCD2NS,NCD2SD
      COMMON / YOMDDRV  / NINTESC,NREALSC,NCHARSC
C-----------------------------------------------------------------------------------------
# 12 "oulan_init.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 13 "oulan_init.f"

# 1 "yompin.h"
C-----------------------------------------------------------------------------------------
C  CD YOMPIN   : comdeck des pointeurs relatifs au fichier d'obs.
C  ---------     issu de OULAN
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMPIN  / NCILET,NCILBO,
     S                   NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT,
     S                   NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,
     S                   NCIVNM,NCIPPP,NCIPRL,NCIVAR,NCIFLG
C-----------------------------------------------------------------------------------------
# 14 "oulan_init.f"

# 1 "yomtomv.h"
C-----------------------------------------------------------------------------------------
C  CD YOMTOMV  : comdeck des pointeurs relatifs aux types d'obs., de
C  ----------    messages et de variables
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      INTEGER   NVNUMB(JPNUMV)
C
      COMMON / YOMTPO  / NSYNOP,NAIREP,NSATOB,NDRIBU,NTEMP,NPILOT,
     S                   NSATEM,NPAOB,NSCATT,NRAWRA
C
      COMMON / YOMTPM  / NSRSCD,NATSCD,NSYNOR,NSHSCD,NABSCD,NSHRED,
     S                   NATSHS,NAIRCD,NCODAR,NCOLBA,NAMDAR,NACARS,
     S                   NSIMAI,NSTBCD,NSST  ,NDRBCD,NBATHY,NTESAC,
     S                   NDERS1,NLDTCD,NSHTCD,NTDROP,NROCOB,NROCSH,
     S                   NMBTMP,NSIMTE,NLDPCD,NSHPCD,NWPPCD,NSTMCD,
     S                   NSTOVS,NSTDWL,NSTTOV,NGTSTB,NGTST1,NGTST2,
     S                   NGTHRB,NGTHR1,NGTHR2,NSSMI ,NPABCD,NSCAT1,
     S                   NSCAT2,NSCAT3,NRARA1
C
      COMMON / YOMVCO  / NPRESVC,NHEIGVC,NTOVCVC,NSCACVC
C
      COMMON / YOMTPV  / NVNUMB
C-----------------------------------------------------------------------------------------
# 15 "oulan_init.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 16 "oulan_init.f"

# 1 "yomctpm.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCTPM  : comdeck des types de messages dans la BDM
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      CHARACTER CLNMS(JPNXBDM)*10
C
      COMMON / YOMCTPM / CLNMS
C-----------------------------------------------------------------------------------------
# 17 "oulan_init.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 18 "oulan_init.f"
C
      REAL*8   ZUN
C
      ZUN = 1.
C
C--------------------------------------------------------------------
C
C  - 1 -  initialisation comdeck YOMDDRP
C         ------------------------------
C
 100  CONTINUE
C
      NLENCD1  = 3072
      NLEND1I  = 1024
      NLEND1C  = 1024
      NLEND1R  = 1024
C
      NCD1LN   =   1
      NCD1IS   =   2
      NCD1TF   =   3
      NCD1TS   =   4
      NCD1IL   =   5
      NCD1LFS  =   6
      NCD1LSS  =   7
      NCD1NL   =   8
      NCD1CT   =   9
      NCD1CD   =  10
      NCD1OT   =  11
      NCD1OD   =  12
      NCD1NS   =  13
      NCD1OP   =  14
      NCD1NPU  =  15
      NCD1NUP  =  16
      NCD1AD   =  17
      NCD1ND   =  18
      NCD1DR   =  19
      NCD1LD   =  20
      NCD1MR   =  21
      NCD1RM   =  22
      NCD1NF   =  23
      NCD1SQ   =  24
      NCD1TM   =  25
      NCD1MOT  =  26
      NCD1TO   =  27
      NCD1NSY  =  28
      NCD1NAI  =  29
      NCD1NSA  =  30
      NCD1NDB  =  31
      NCD1NTE  =  32
      NCD1NPI  =  33
      NCD1NSM  =  34
      NCD1NT   =  35
      NCD1NPA  =  36
      NCD1NSC  =  37
      NCD1NRR  =  38
      NCD1NAL  =  51
      NCD1TVA  =  52
      NCD1CON  =  53
      NCD1NST  =  54
      NCD1NC   =  55
      NCD1BLB  =  56
      NCD11DL  =  57
      NCD11DV  =  58
      NCD11DS  =  59
      NCD1MPF  =  60
      NCD1MSV  =  61
      NCD1MLV  =  62
      NCD1MUV  =  63
C
      NCD1PV1  =   1
      NCD1PV2  =   2
      NCD1PV3  =   3
      NCD1PV4  =   4
      NCD1PV5  =   5
      NCD1PV6  =   6
      NCD1PV7  =   7
      NCD1PV8  =   8
      NCD1EN1  =   1 + NCD1PV8
      NCD1EN2  =   2 + NCD1PV8
      NCD1EN3  =   3 + NCD1PV8
      NCD1EN4  =   4 + NCD1PV8
      NCD1EN5  =   5 + NCD1PV8
      NCD1EN6  =   6 + NCD1PV8
      NCD1EN7  =   7 + NCD1PV8
      NCD1EN8  =   8 + NCD1PV8
      NCD1EN9  =   9 + NCD1PV8
      NCD1EN10 =  10 + NCD1PV8
      NCD1EN11 =  11 + NCD1PV8
      NCD1EN12 =  12 + NCD1PV8
      NCD1EN13 =  13 + NCD1PV8
      NCD1EN14 =  14 + NCD1PV8
      NCD1EN15 =  15 + NCD1PV8
      NCD1EN16 =  16 + NCD1PV8
      NCD1VAT  =   1 + NCD1EN16
C
      NLENCD2  = 3072
      NLEND2I  = 1024
      NLEND2C  = 1024
      NLEND2R  = 1024
C
      NCD2LN   =    1
      NCD2NI   =    2
      NCD2T1   =    3
      NCD2T2   =    4
      NCD2IL   =    5
      NCD2LFS  =    6
      NCD2LSS  =    7
      NCD2LND  =    8
      NCD2TL   =    9
      NCD2TY   =   10
      NCD2TM   =   11
      NCD2SAI1 =   12
      NCD2SAT1 =   13
      NCD2SAI2 =   14
      NCD2SAT2 =   15
      NCD2SAI3 =   16
      NCD2SAT3 =   17
      NCD2SAI4 =   18
      NCD2SAT4 =   19
      NCD2SAI5 =   20
      NCD2SAT5 =   21
      NCD2SAI6 =   22
      NCD2SAT6 =   23
      NCD2NS   =   26
      NCD2SD   =   27
C
      NINTESC  =    1
      NREALSC  =    2
      NCHARSC  =    3
C
C--------------------------------------------------------------------
C
C  - 2 -  initialisation comdeck YOMLWP
C         -----------------------------
C
 200  CONTINUE
C
      NLNFHI   =   28
      NLNFHC   =    8
      NLNFHR   =    6
      NLNOHI   =    0
      NLNOHC   =    0
      NLNOHR   =    0
      NLNFBI   =    8
      NLNFBC   =    0
      NLNFBR   =   12
      NLNRBI   =    1
      NLNRBC   =    0
      NLNRBR   =    2
      NLNOBI   =    0
      NLNOBC   =    0
      NLNOBR   =    0
C
      NCMFHL   = NLNFHI + NLNFHR + NLNFHC
      NCMOHL   = NLNOHI + NLNOHR + NLNOHC
      NCMFBL   = NLNFBI + NLNFBR + NLNFBC
      NCMRBL   = NLNRBI + NLNRBR + NLNRBC
      NCMOBL   = NLNOBI + NLNOBR + NLNOBC
C
      NCMLET   = NCMFHL + NCMOHL
      NCMLBO   = NCMFBL + NCMRBL + NCMOBL
C
      NCMRLN   =    1
      NCMIRLN  =    2
      NCMHLN   =    3
      NCMIHLN  =    4
      NCMHFLN  =    5
      NCMFHILN =    6
      NCMFHCLN =    7
      NCMOHILN =    8
      NCMBLN   =    9
      NCMBILN  =   10
      NCMBFL   =   11
      NCMBFIL  =   12
      NCMBRL   =   13
      NCMBRIL  =   14
      NCMBTL   =   15
      NCMBTIL  =   16
      NCMONM   =   17
      NCMOTP   =   18
      NCMOCH   =   19
      NCMDAT   =   20
      NCMETM   =   21
      NCMNLV   =   22
      NCMRFL   =   23
      NCMRST   =   24
      NCMREV1  =   25
      NCMRBLE  =   26
      NCMBOX   =   27
      NCMSTD   =   28
C
      NCMSID   =   29
      NCMSID2  =   30
      NCMSID3  =   31
      NCMSID4  =   32
      NCMSID5  =   33
      NCMSID6  =   34
      NCMSID7  =   35
      NCMSID8  =   36
C
      NCMLAT   =   37
      NCMLON   =   38
      NCMALT   =   39
      NCMMOR   =   40
      NCMTLA   =   41
      NCMTLO   =   42
C
      NCMINS   =    1
      NCMREV2  =    2
      NCMSOE   =    3
      NCMCHU   =    4
      NCMDPT   =    5
      NCMSLC   =    6
      NCMVS1   =    7
      NCMOZO   =    8
      NCMVS2   =    9
      NCMPP1   =   10
      NCMCLC   =   11
      NCMVS3   =   12
      NCMLSQ   =   13
      NCMHLS   =   14
      NCMSKT   =   15
      NCMPP2   =   16
      NCMVS4   =   17
      NCM1DIT  =   18
      NCM1DER  =   19
      NCM1DCU  =   20
      NCM1DCU1 =   21
      NCM1DPF  =   22
      NCM11DIN =   23
      NCM11DFI =   24
      NCM11DS  =   25
      NCM1DBP  =    1
      NCM1DAP  =    2
      NCM1DBST =    3
      NCM1DAST =    4
      NCM1DB2T =    5
      NCM1DA2T =    6
      NCM1DB2Q =    7
      NCM1DA2Q =    8
      NCM1DBME =    9
      NCM1DAME =   10
      NCM1DBTO =   11
      NCM1DATO =   12
      NCM1DBCP =   13
      NCM1DACP =   14
      NCM1DBCA =   15
      NCM1DACA =   16
      NCM11DL  =   17
      NCM1DVP  =    1
      NCM1DVT1 =    2
      NCM1DVT2 =    3
      NCM1DVQ1 =    4
      NCM1DVQ2 =    5
C
      NO1DVLV   =  40
      NO1DVVA   =   5
      NO1DVSLV  =  16
      NLNOHITOV =   2
      NLNOHTOV  = NCM11DS + NCM11DL + NO1DVLV*NO1DVVA
C
      NCMVNM   =    1
      NCMVCO   =    2
      NCMRDFL  =    3
      NCMFLG   =    4
      NCMDSTA  =    5
      NCMDEV1  =    6
      NCMDBLE  =    7
      NCMESQN  =    8
C
      NCMPPP   =    9
      NCMPRL   =   10
      NCMVAR   =   11
      NCMOMN   =   12
      NCMOMF   =   13
      NCMFOE   =   14
      NCMOER   =   15
      NCMRER   =   16
      NCMPER   =   17
      NCMFGE   =   18
      NCMFGC1  =   19
      NCMFGC2  =   20
C
      NCMRBVC  =    1
      NCMRBPIO =    1
      NCMRBOE  =    2
C
C--------------------------------------------------------------------
C
C  - 3 -  initialisation comdeck YOMTOMV
C         ------------------------------
C
 300  CONTINUE
C
      NSYNOP   =    1
      NAIREP   =    2
      NSATOB   =    3
      NDRIBU   =    4
      NTEMP    =    5
      NPILOT   =    6
      NSATEM   =    7
      NPAOB    =    8
      NSCATT   =    9
      NRAWRA   =   10
C
      NSRSCD   =   11
      NATSCD   =   14
      NSYNOR   =   15
      NSHSCD   =   21
      NABSCD   =   22
      NSHRED   =   23
      NATSHS   =   24
      NAIRCD   =  141
      NCODAR   =   41
      NCOLBA   =  241
      NAMDAR   =  144
      NACARS   =  145
      NSIMAI   =  142
      NSTBCD   =   88
      NSST     =  188
      NDRBCD   =  165
      NBATHY   =   63
      NTESAC   =   64
      NDERS1   =  160
      NLDTCD   =   35
      NSHTCD   =   36
      NTDROP   =  135
      NROCOB   =   39
      NROCSH   =   40
      NMBTMP   =   37
      NSIMTE   =  137
      NLDPCD   =   32
      NSHPCD   =   33
      NWPPCD   =   34
      NSTMCD   =   86
      NSTOVS   =  186
      NSTDWL   =  185
      NSTTOV   =  184
      NGTSTB   =  200
      NGTST1   =  201
      NGTST2   =  202
      NGTHRB   =  210
      NGTHR1   =  211
      NGTHR2   =  212
      NSSMI    =  215
      NPABCD   =  180
      NSCAT1   =    8
      NSCAT2   =  122
      NSCAT3   =  123
      NRARA1   =    1
C
      NPRESVC  =    1
      NHEIGVC  =    2
      NTOVCVC  =    3
      NSCACVC  =    4
C
      NVNUMB( 1) =   3
      NVNUMB( 2) =   4
      NVNUMB( 3) =   1
      NVNUMB( 4) =  57
      NVNUMB( 5) =  29
      NVNUMB( 6) =   9
      NVNUMB( 7) =  58
      NVNUMB( 8) =   2
      NVNUMB( 9) =  59
      NVNUMB(10) =  39
      NVNUMB(11) =  40
      NVNUMB(12) =  11
      NVNUMB(13) =  30
      NVNUMB(14) =  60
      NVNUMB(15) =  61
      NVNUMB(16) =  62
      NVNUMB(17) =  63
      NVNUMB(18) =  64
      NVNUMB(19) =  65
      NVNUMB(20) =  66
      NVNUMB(21) =  67
      NVNUMB(22) =  68
      NVNUMB(23) =  69
      NVNUMB(24) =  70
      NVNUMB(25) =  71
      NVNUMB(26) =  72
      NVNUMB(27) =  73
      NVNUMB(28) =  74
      NVNUMB(29) =  75
      NVNUMB(30) =  76
      NVNUMB(31) =  77
      NVNUMB(32) =  78
      NVNUMB(33) =  79
      NVNUMB(34) =  80
      NVNUMB(35) =  81
      NVNUMB(36) =  82
      NVNUMB(37) =  83
      NVNUMB(38) =  84
      NVNUMB(39) =  85
      NVNUMB(40) =  86
      NVNUMB(41) =  87
      NVNUMB(42) =  88
      NVNUMB(43) =  89
      NVNUMB(44) =  90
      NVNUMB(45) =  91
      NVNUMB(46) =  92
      NVNUMB(47) = 110
      NVNUMB(48) = 111
      NVNUMB(49) = 112
      NVNUMB(50) = 119
      NVNUMB(51) = 120
      NVNUMB(52) = 121
      NVNUMB(53) = 122
      NVNUMB(54) =   5
      NVNUMB(55) =   6
      NVNUMB(56) =  41
      NVNUMB(57) =  42
      NVNUMB(58) =  19
      NVNUMB(59) = 200
      NVNUMB(60) = 123
      NVNUMB(61) = 124
      NVNUMB(62) = 125
      NVNUMB(63) =   7
      NVNUMB(64) = 126
      NVNUMB(65) = 127
      NVNUMB(66) =   8
      NVNUMB(67) =  56
      NVNUMB(68) = 130
C
C--------------------------------------------------------------------
C
C  - 4 -  initialisation comdeck YOMCSTS
C         ------------------------------
C
 400  CONTINUE
C
C  4.1  unites logiques
C       ---------------
C
      NULOUT   = 6
      NULOBI   = 1
      NULNAM   = 5
C
C  4.2  valeurs manquantes
C       ------------------
C
      NABSI    = 999999
      RABSI    = 1.7000E+38
      NABSO    = NABSI
      RABSO    = RABSI
C
C  4.3  constantes fondamentales
C       ------------------------
C
      RPI   = 2. * ASIN(1.)
      RCLUM = 299792458.
      RHPLA = 6.6260755E-34
      RKBOL = 1.380658E-23
      RNAVO = 6.0221367E+23
C
C  4.4  constantes relatives a la geoide
C       --------------------------------
C
      RG    = 9.80665
      RA    = 6371229.
      R1SA  = SNGL(1.D0/DBLE(RA))
C
C   4.5  constantes radiatives
C        ---------------------
C
      RSIGMA = 2. * RPI**5 * RKBOL**4 / ( 15.* RCLUM**2 * RHPLA**3 )
      RI0    = 1370.
C
C  4.6  constantes thermodynamique, phase gazeuse
C       -----------------------------------------
C
      R      = RNAVO * RKBOL
      RMD    = 28.9644
      RMV    = 18.0153
      RMO3   = 47.9942
      RD     = 1000. * R / RMD
      RV     = 1000. * R / RMV
      RCPD   = 3.5 * RD
      RCVD   = RCPD - RD
      RCPV   = 4. * RV
      RCVV   = RCPV - RV
      RKAPPA = RD / RCPD
      RETV   = RV / RD - 1.
C
C  4.7  constante thermodynamique, phase liquide
C       ----------------------------------------
C
      RCW    = 4218.
C
C  4.8  constante thermodynamique, phase solide
C       ----------------------------------------
C
      RCS    = 2106.
C
C  4.9  constantes thermodynamiques, transition de phases
C       -------------------------------------------------
C
      RTT    = 273.16
      RDT    = 11.82
      RLVTT  = 2.5008E+6
      RLSTT  = 2.8345E+6
      RLVZER = RLVTT + RTT * (RCW-RCPV)
      RLSZER = RLSTT + RTT * (RCS-RCPV)
      RLMLT  = RLSTT - RLVTT
      RATM   = 100000.
C
C  4.10  tension de vapeur saturante
C        ---------------------------
C
      RESTT  = 611.14
      RGAMW  = (RCW-RCPV) / RV
      RBETW  = RLVTT/RV + RGAMW*RTT
      RALPW  = LOG(RESTT) + RBETW/RTT + RGAMW*LOG(RTT)
      RGAMS  = (RCS-RCPV) / RV
      RBETS  = RLSTT/RV + RGAMS*RTT
      RALPS  = LOG(RESTT) + RBETS/RTT + RGAMS*LOG(RTT)
      RGAMD  = RGAMS - RGAMW
      RBETD  = RBETS - RBETW
      RALPD  = RALPS - RALPW
C
C  4.11  autres constantes
C        -----------------
C
      RDERAD   = RPI / 180.
      RADDEG   = 180. / RPI
      RLOG10   = ALOG(10.)
      RCOEF    = RD * RLOG10 / RG
      REPSILON = 1.E-15
C
C--------------------------------------------------------------------
C
C  - 5 -  initialisation comdeck YOMCTPM
C         ------------------------------
C
 500  CONTINUE
C
      DO J=1,JPNXBDM
         CLNMS(J) = '          '
      ENDDO
C
C     CLNMS( 11) = 'SYNOP     '      SYNOP
C     CLNMS( 14) = 'SYNOP     '      SYNOP automatique
C     CLNMS( 15) = 'SYNOR     '      SYNOR
C     CLNMS( 21) = 'SHIP      '      SHIP
C     CLNMS( 24) = 'SHIP      '      SHIP automatique
C     CLNMS( 32) = 'PILOT     '      PILOT
C     CLNMS( 33) = 'PILOTSHIP '      PILOT SHIP
C     CLNMS( 35) = 'TEMP      '      TEMP
C     CLNMS( 36) = 'TEMPSHIP  '      TEMP SHIP
C     CLNMS( 37) = 'TEMPMOBIL '      TEMP mobile
C     CLNMS( 63) = 'BATHY     '      BATHY
C     CLNMS( 64) = 'TESAC     '      TESAC
C     CLNMS( 86) = 'SATEM     '      SATEM 500 km
C     CLNMS( 88) = 'SATOB     '      SATOB
C     CLNMS(135) = 'TEMPDROP  '      TEMP DROP
C     CLNMS(141) = 'AIREP     '      AIREP
C     CLNMS(144) = 'AMDAR     '      AMDAR
C     CLNMS(145) = 'ACAR      '      ACAR
C     CLNMS(165) = 'BUOY      '      BUOY
C     CLNMS(186) = 'TOVS120   '      TOVS
C     CLNMS(213) = 'RADIANCE  '      RADIANCE
C
      CLNMS( 11) = 'SYNOP     '
      CLNMS( 14) = 'SYNOP     '
      CLNMS( 15) = 'SYNOR     '
      CLNMS( 21) = 'SHIP      '
      CLNMS( 24) = 'SHIP      '
      CLNMS( 32) = 'PILOT     '
      CLNMS( 33) = 'PILOTSHIP '
      CLNMS( 35) = 'TEMP      '
      CLNMS( 36) = 'TEMPSHIP  '
      CLNMS( 37) = 'TEMPMOBIL '
      CLNMS( 63) = 'BATHY     '
      CLNMS( 64) = 'TESAC     '
      CLNMS( 86) = 'SATEM     '
      CLNMS( 88) = 'SATOB     '
      CLNMS(135) = 'TEMPDROP  '
      CLNMS(141) = 'AIREP     '
      CLNMS(144) = 'AMDAR     '
      CLNMS(145) = 'ACAR      '
      CLNMS(165) = 'BUOY      '
      CLNMS(186) = 'TOVS120   '
      CLNMS(213) = 'RADIANCE  '
C
C--------------------------------------------------------------------
C
C  - 6 -  initialisation des NAMELIST NADIRS et NANBOB
C         --------------------------------------------
C
 600  CONTINUE
C
C  - 6.1 -  initialisation  NADIRS
C           ----------------------
      NDATE        = 0
      NRESO        = 0
      NDIFFM1      = 0
      NDIFFP1      = 0
      NDIFFM2      = 0
      NDIFFP2      = 0
      NRESUPD      = 0
      NODEPT       = 0
      NINIT        = 0
C
      LSYNOP       = .FALSE.
      LSHIP        = .FALSE.
      LSYNOR       = .FALSE.
      LAIREP       = .FALSE.
      LAMDAR       = .FALSE.
      LSATOB       = .FALSE.
      LSATGEO      = .FALSE.
      LBUOY        = .FALSE.
      LBATHY       = .FALSE.
      LTESAC       = .FALSE.
      LTEMP        = .FALSE.
      LTEMPSHIP    = .FALSE.
      LTEMPMOBIL   = .FALSE.
      LPILOT       = .FALSE.
      LPILOTSHIP   = .FALSE.
      LPILOTMOBIL  = .FALSE.
      LSATEM       = .FALSE.
      LTOVS120     = .FALSE.
      LHIRS        = .FALSE.
      LMSU         = .FALSE.
      LSSU         = .FALSE.
      LTVQEP       = .FALSE.
      LERS1UWI     = .FALSE.
      LZONEA       = .TRUE.
      LZONEB       = .FALSE.
      LZONEC       = .FALSE.
      LNIVPA       = .FALSE.
      LNIVPB       = .FALSE.
      LNIVPC       = .FALSE.
      LINCRE       = .FALSE.
      LRH2Q        = .FALSE.
C
      ALANZA       = 90.
      ALASZA       = -90.
      ALOOZA       = -180.
      ALOEZA       = 180.
C
      ALANZB       = 0.
      ALASZB       = 0.
      ALOOZB       = 0.
      ALOEZB       = 0.
C
      ALANZC       = 0.
      ALASZC       = 0.
      ALOOZC       = 0.
      ALOEZC       = 0.
C
      NIVPHA       = 1
      NIVPBA       = 200000
C
      NIVPHB       = 0
      NIVPBB       = 0
C
      NIVPHC       = 0
      NIVPBC       = 0
C
      DO JST=1,JPXSTSAT
         MSTSATID(JST) = 0
      ENDDO
C
      DO JST=1,JPXSTPRD
         MSTPRDID(JST) = 0
      ENDDO
C
      NBSTSAT      = 3
C
C  1 --> NOAA-11
C  2 --> NOAA-12
C  3 --> NOAA-14
C
      NBSTPRD      = 2
C
C  1 --> Lannion
C  2 --> Nesdis
C
      MSTSATID(1)  = 203
      MSTSATID(2)  = 204
      MSTSATID(3)  = 205
      MSTPRDID(1)  = 211
      MSTPRDID(2)  =   7
C
C  - 6.2 -  initialisation  NANBOB
C           ----------------------
C
      NBSYNOP      = 0
      NBSHIP       = 0
      NBSYNOR      = 0
      NBAIREP      = 0
      NBAMDAR      = 0
      NBACAR       = 0
      NBSATOB      = 0
      NBSATGEO     = 0
      NBBUOY       = 0
      NBBATHY      = 0
      NBTESAC      = 0
      NBTEMP       = 0
      NBTEMPSHIP   = 0
      NBTEMPDROP   = 0
      NBTEMPMOBIL  = 0
      NBPILOT      = 0
      NBPILOTSHIP  = 0
      NBPILOTMOBIL = 0
      NBSATEM      = 0
      NBTOVS120    = 0
      NBERS1UWI    = 0
C
C--------------------------------------------------------------------
C
C  - 7 -  initialisation comdeck YOMPIN
C         -----------------------------
C
 700  CONTINUE
C
      NCILET   =   12
      NCILBO   =    5
C
      NCIRLN   =    1
      NCIOTP   =    2
      NCIOCH   =    3
      NCILAT   =    4
      NCILON   =    5
      NCIDAT   =    6
      NCIETM   =    7
      NCISID   =    8
      NCIALT   =    9
      NCINLV   =   10
      NCIRFL   =   11
      NCISTD   =   12
C
      NCIVNM   =    1
      NCIPPP   =    2
      NCIPRL   =    3
      NCIVAR   =    4
      NCIFLG   =    5
C
C--------------------------------------------------------------------
C
C  - 8 -  fin du sous-programme
C          ---------------------
C
 800  CONTINUE
C
      RETURN
      END
# 1 "oulan_namelist.f"
      SUBROUTINE OULAN_NAMELIST
C-----------------------------------------------------------------------
C  SP OULAN_NAMELIST : lecture des NAMELISTS
C  -----------------
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
C

# 1 "pardimo.h"
C-----------------------------------------------------------------------------------------
C  CD PARDIMO  : comdeck des PARAMETER
C  ----------
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      PARAMETER ( JPNUMV   = 68      , JPNOTP   = 10      )
      PARAMETER ( JPPDDR   = 1024    , JPTDDR   = 3072    )
      PARAMETER ( JPNXBDM  = 250     , JPXSBSAT = 10      )
      PARAMETER ( JPXSTSAT = 3       , JPXSTPRD = 2       )
      PARAMETER ( JPXDIM   = 6000000 , JPXOLN   = 10000   )
      PARAMETER ( JPNVAS   = 9       , JPNBDB   = 10000   )
      PARAMETER ( JPONCZ   = 14      , JPNNCZ   = 7       )
      PARAMETER ( JPONCH   = 3       , JPNNCH   = 3       )
C-----------------------------------------------------------------------------------------
# 11 "oulan_namelist.f"

# 1 "nanbob.h"
C-----------------------------------------------------------------------
C  NA NANBOB: NAMELIST contenant les nombres maximums d'observations a
C  ---------  extraire, par types de messages
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      NAMELIST / NANBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,
     S                    NBACAR,NBSATOB,NBSATGEO,NBBUOY,NBBATHY,
     S                    NBTESAC,NBTEMP,NBTEMPSHIP,NBTEMPDROP,
     S                    NBTEMPMOBIL,NBPILOT,NBPILOTSHIP,
     S                    NBPILOTMOBIL,NBSATEM,NBTOVS120,NBERS1UWI
C-----------------------------------------------------------------------
# 12 "oulan_namelist.f"

# 1 "yomdirs.h"
C-----------------------------------------------------------------------
C  CD YOMDIRS : comdeck correspondant a la NAMELIST NADIRS, contenant
C  ----------   les directives pour le programme OULAN
C  Auteur        : Ph. Caille                                  11/94
C  Modifications :
C-----------------------------------------------------------------------
      INTEGER   MSTSATID(JPXSTSAT),MSTPRDID(JPXSTPRD)
C
      COMMON / YOMDIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                    NRESUPD,NODEPT,NINIT,
     S                    LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                    LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                    LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                    LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                    LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                    LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                    LINCRE,LRH2Q,
     S                    ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                    ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                    NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                    NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 13 "oulan_namelist.f"

# 1 "nadirs.h"
C-----------------------------------------------------------------------
C  NA NADIRS : NAMELIST NADIRS, contenant les directives pour le
C  ---------   programme OULAN
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      NAMELIST / NADIRS  / NDATE,NRESO,NDIFFM1,NDIFFP1,NDIFFM2,NDIFFP2,
     S                     NRESUPD,NODEPT,NINIT,
     S                     LSYNOP,LSHIP,LSYNOR,LAIREP,LAMDAR,LACAR,
     S                     LSATOB,LSATGEO,LBUOY,LBATHY,LTESAC,LTEMP,
     S                     LTEMPSHIP,LTEMPDROP,LTEMPMOBIL,LPILOT,
     S                     LPILOTSHIP,LPILOTMOBIL,LSATEM,LTOVS120,
     S                     LHIRS,LMSU,LSSU,LTVQEP,LERS1UWI,
     S                     LZONEA,LZONEB,LZONEC,LNIVPA,LNIVPB,LNIVPC,
     S                     LINCRE,LRH2Q,
     S                     ALANZA,ALASZA,ALOOZA,ALOEZA,ALANZB,ALASZB,
     S                     ALOOZB,ALOEZB,ALANZC,ALASZC,ALOOZC,ALOEZC,
     S                     NIVPHA,NIVPBA,NIVPHB,NIVPBB,NIVPHC,NIVPBC,
     S                     NBSTSAT,NBSTPRD,MSTSATID,MSTPRDID
C-----------------------------------------------------------------------
# 14 "oulan_namelist.f"

# 1 "yomnbob.h"
C-----------------------------------------------------------------------
C  CD YOMNBOB: COMMON contenant les nombres maximums d'observations a
C  ---------   extraire, par types de messages
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      COMMON / YOMNBOB / NBSYNOP,NBSHIP,NBSYNOR,NBAIREP,NBAMDAR,NBACAR,
     S                   NBSATOB,NBSATGEO,NBBUOY,NBBATHY,NBTESAC,NBTEMP,
     S                   NBTEMPSHIP,NBTEMPDROP,NBTEMPMOBIL,NBPILOT,
     S                   NBPILOTSHIP,NBPILOTMOBIL,NBSATEM,NBTOVS120,
     S                   NBERS1UWI
C-----------------------------------------------------------------------
# 15 "oulan_namelist.f"

# 1 "yomdate.h"
C-----------------------------------------------------------------------
C  CD YOMDATE : fourchettes temporelles pour les extractions
C  ---------
C  Auteur        : Ph. Caille 11/94
C  Modifications :
C-----------------------------------------------------------------------
      CHARACTER CDATDEB(3)*14,CDATFIN(3)*14
C
      COMMON / YOMDATE / CDATDEB,CDATFIN
C-----------------------------------------------------------------------
# 16 "oulan_namelist.f"

# 1 "yomlwp.h"
C-----------------------------------------------------------------------------------------
C  CD YOMLWP   : comdeck des pointeurs relatifs aux locomotives et wagons
C  ---------     (headers et bodies)
C
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMLWLI / NLNFHI,NLNFHC,NLNFHR,NLNOHI,NLNOHC,NLNOHR,
     S                   NLNFBI,NLNFBC,NLNFBR,NLNRBI,NLNRBC,NLNRBR,
     S                   NLNOBI,NLNOBC,NLNOBR,
     S                   NCMFHL,NCMOHL,NCMFBL,NCMRBL,NCMOBL,
     S                   NCMRLN,NCMIRLN,NCMHLN,NCMIHLN,NCMHFLN,
     S                   NCMFHILN,NCMFHCLN,NCMOHILN,NCMBLN,NCMBILN,
     S                   NCMBFL,NCMBFIL,NCMBRL,NCMBRIL,NCMBTL,
     S                   NCMBTIL,NCMONM,NCMOTP,NCMOCH,NCMDAT,NCMETM,
     S                   NCMNLV,NCMRFL,NCMRST,NCMREV1,NCMRBLE,NCMBOX,
     S                   NCMSTD
C
      COMMON / YOMLWLC / NCMSID,NCMSID2,NCMSID3,NCMSID4,NCMSID5,
     S                   NCMSID6,NCMSID7,NCMSID8
C
      COMMON / YOMLWLR / NCMLAT,NCMLON,NCMALT,NCMMOR,NCMTLA,NCMTLO
C
      COMMON / YOMLWLO / NLNOHTOV,NLNOHITOV,NO1DVLV,NO1DVVA,NO1DVSLV,
     S                   NCMINS,NCMREV2,NCMSOE,NCMCHU,NCMDPT,
     S                   NCMSLC,NCMVS1,NCMOZO,NCMVS2,NCMPP1,NCMCLC,
     S                   NCMVS3,NCMLSQ,NCMHLS,NCMSKT,NCMPP2,NCMVS4,
     S                   NCM1DIT,NCM1DER,NCM1DCU,NCM1DCU1,NCM1DPF,
     S                   NCM11DIN,NCM11DFI,NCM11DS,NCM1DBP,NCM1DAP,
     S                   NCM1DBST,NCM1DAST,NCM1DB2T,NCM1DA2T,NCM1DB2Q,
     S                   NCM1DA2Q,NCM1DBME,NCM1DAME,NCM1DBTO,NCM1DATO,
     S                   NCM1DBCP,NCM1DACP,NCM1DBCA,NCM1DACA,NCM11DL,
     S                   NCM1DVP,NCM1DVT1,NCM1DVT2,NCM1DVQ1,NCM1DVQ2
C
      COMMON / YOMLWWI / NCMVNM,NCMVCO,NCMRDFL,NCMFLG,NCMDSTA,NCMDEV1,
     S                   NCMDBLE,NCMESQN
C
      COMMON / YOMLWWR / NCMPPP,NCMPRL,NCMVAR,NCMOMN,NCMOMF,NCMFOE,
     S                   NCMOER,NCMRER,NCMPER,NCMFGE,NCMFGC1,NCMFGC2
C
      COMMON / YOMLWRD / NCMRBVC,NCMRBPIO,NCMRBOE
C
      COMMON / YOMLWTR / NCMLET,NCMLBO
C-----------------------------------------------------------------------------------------
# 17 "oulan_namelist.f"

# 1 "yomcsts.h"
C-----------------------------------------------------------------------------------------
C  CD YOMCSTS  : comdeck des constantes utilisees dans OULAN
C  ----------
C  Ph. Caille    09.01.1996
C-----------------------------------------------------------------------------------------
      COMMON / YOMCSTS /
     S   NULOUT,NULOBI,NULNAM,
     S   NABSI,NABSO,RABSI,RABSO,
     S   RPI,RCLUM,RHPLA,RKBOL,RNAVO,RG,RA,R1SA,RSIGMA,RI0,R,RMD,RMV,
     S   RMO3,RD,RV,RCPD,RCPV,RCVV,RKAPPA,RETV,RCW,RCS,RTT,RDT,RLVTT,
     S   RLSTT,RLVZER,RLSZER,RLMLT,RATM,RESTT,RGAMW,RBETW,RALPW,
     S   RGAMS,RBETS,RALPS,RGAMD,RBETD,RALPD,
     S   RDERAD,RADDEG,RLOG10,RCOEF,REPSILON
C-----------------------------------------------------------------------------------------
# 18 "oulan_namelist.f"
C
      CHARACTER   CL_EXP_RESS_UTIL*31,CL_DATE_RESS_PROD*14
      CHARACTER   CL_DATE_RUTIL*14
      CHARACTER   CLTYPO(26)*3,CLMOIS(12)*9,CLADAT*20,CLERESO*10
      CHARACTER   CLIMP1*90,CLIMP2*90,CLIMP3*90,CLIMP4*90,CLIMP5*90
      CHARACTER   CLBLAN*30,CLNBOB(26)*5,CLABORT*15
      CHARACTER   CLINCR*3,CLRH2Q*3
      INTEGER     ILNMOIS(12)
C
      CLADAT        = '                    '
      CLERESO       = '   heures '
      CLABORT       = 'EXT_NAME       '
      CDATDEB(1)    = '              '
      CDATDEB(2)    = '              '
      CDATFIN(1)    = '              '
      CDATFIN(2)    = '              '
C
      CLMOIS( 1)    = 'janvier  '
      CLMOIS( 2)    = 'fevrier  '
      CLMOIS( 3)    = 'mars     '
      CLMOIS( 4)    = 'avril    '
      CLMOIS( 5)    = 'mai      '
      CLMOIS( 6)    = 'juin     '
      CLMOIS( 7)    = 'juillet  '
      CLMOIS( 8)    = 'aout     '
      CLMOIS( 9)    = 'septembre'
      CLMOIS(10)    = 'octobre  '
      CLMOIS(11)    = 'novembre '
      CLMOIS(12)    = 'decembre '
C
      ILNMOIS( 1)   =  8
      ILNMOIS( 2)   =  8
      ILNMOIS( 3)   =  5
      ILNMOIS( 4)   =  6
      ILNMOIS( 5)   =  4
      ILNMOIS( 6)   =  5
      ILNMOIS( 7)   =  8
      ILNMOIS( 8)   =  5
      ILNMOIS( 9)   = 11
      ILNMOIS(10)   =  9
      ILNMOIS(11)   = 10
      ILNMOIS(12)   = 10
C
      CLIMP1( 1:45) = '  lat. nord zone A  : -xxx.xx   lat. nord zon'
      CLIMP1(46:90) = 'e B  : -xxx.xx   lat. nord zone C  : -xxx.xx '
      CLIMP2( 1:45) = '  lat. sud zone A   : -xxx.xx   lat. sud zone'
      CLIMP2(46:90) = ' B   : -xxx.xx   lat. sud zone C   : -xxx.xx '
      CLIMP3( 1:45) = '  lon. ouest zone A : -xxx.xx   lon. ouest zo'
      CLIMP3(46:90) = ' B   : -xxx.xx   lon. ouest zone C : -xxx.xx '
      CLIMP4( 1:45) = '  lon. est zone A   : -xxx.xx   lon. est zone'
      CLIMP4(46:90) = ' B   : -xxx.xx   lon. est zone C   : -xxx.xx '
      CLIMP5( 1:30) = '         LZONEA = .F.         '
      CLIMP5(31:60) = '         LZONEB = .F.         '
      CLIMP5(61:90) = '         LZONEC = .F.         '
C
      CLBLAN        = '                              '
C
C-----------------------------------------------------------------------
C
 100  CONTINUE
C
      OPEN (NULNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED')
      READ (NULNAM,NADIRS,ERR=101,END=102)
      REWIND (NULNAM)
      READ (NULNAM,NANBOB,ERR=103,END=104)
      CLOSE (NULNAM)
      GOTO 200
C
 101  WRITE (NULOUT,407)
      CALL OULAN_ERREUR(CLABORT)
C
 102  WRITE (NULOUT,408)
      CALL OULAN_ERREUR(CLABORT)
C
 103  WRITE (NULOUT,409)
      CALL OULAN_ERREUR(CLABORT)
C
 104  WRITE (NULOUT,410)
      CALL OULAN_ERREUR(CLABORT)
C
C-----------------------------------------------------------------------
C
 200  CONTINUE
C
C  Utilisation de la date passee en NAMELIST
C  -----------------------------------------
C
         IF ( NDATE.NE.0 ) THEN
            IANNEE = NDATE / 10000
            IMOIS  = MOD( NDATE/100 , 100 )
            IJOUR  = MOD( NDATE , 100 )
            IHEURE = NRESO
C
C  Calcul de la date d'utilisation des ressources
C  ----------------------------------------------
C
         ELSE
            CL_EXP_RESS_UTIL  = 'heure -00 0000                 '
            CL_DATE_RESS_PROD = CHAR(0)
            I_FORMAT          = 1
            CALL DMT_GET_DU_F( CL_EXP_RESS_UTIL , CL_DATE_RESS_PROD ,
     S                         I_FORMAT , CL_DATE_RUTIL , I_STATUS )
C
               IF ( I_STATUS.EQ.0 ) THEN
                  READ (CL_DATE_RUTIL( 1: 4),'(I4)') IANNEE
                  READ (CL_DATE_RUTIL( 5: 6),'(I2)') IMOIS
                  READ (CL_DATE_RUTIL( 7: 8),'(I2)') IJOUR
                  READ (CL_DATE_RUTIL( 9:10),'(I2)') IHEURE
                  NDATE = IANNEE*10000 + IMOIS*100 + IJOUR
                  NRESO = IHEURE
               ELSE
                  WRITE (NULOUT,*) ' Probleme DMT_GET_DU_F ',
     S                             '  status = ',I_STATUS
                  CALL OULAN_ERREUR(CLABORT)
               ENDIF
C
         ENDIF
C
C  Calcul des fourchettes temporelles
C  ----------------------------------
C
      IHHMNM1 = NDIFFM1
      IHHMNP1 = NDIFFP1
      IHHMNM2 = NDIFFM2
      IHHMNP2 = NDIFFP2
C
      CALL OULAN_FOUR(IANNEE,IMOIS,IJOUR,IHEURE,IHHMNM1,IHHMNP1,
     S                IHHMNM2,IHHMNP2,CDATDEB,CDATFIN)
C
C  Preparation des impressions
C  ---------------------------
C
         IF ( IJOUR.LE.9 ) THEN
            WRITE (CLADAT(1:1),'(I1)') IJOUR
            ID = 3
         ELSE
            WRITE (CLADAT(1:2),'(I2)') IJOUR
            ID = 4
         ENDIF
C
      CLADAT(ID:ID+8) = CLMOIS(IMOIS)
      ID = ID + ILNMOIS(IMOIS)
      WRITE (CLADAT(ID:ID+3),'(I4)') IANNEE
C
         IF ( NRESO.LE.9 ) THEN
            CLERESO(1:1) = '0'
            WRITE (CLERESO(2:2),'(I1)') NRESO
            IF ( NRESO.LE.1 ) CLERESO(9:9) = ' '
         ELSE
            WRITE (CLERESO(1:2),'(I2)') NRESO
         ENDIF
C
         DO 201 J=1,26
         CLTYPO(J) = '   '
         CLNBOB(J) = '     '
 201     CONTINUE
C
      IF ( LSYNOP      ) CLTYPO( 1) = '.T.'
      IF ( LSHIP       ) CLTYPO( 2) = '.T.'
      IF ( LSYNOR      ) CLTYPO( 3) = '.T.'
      IF ( LAIREP      ) CLTYPO( 4) = '.T.'
      IF ( LAMDAR      ) CLTYPO( 5) = '.T.'
      IF ( LACAR       ) CLTYPO( 6) = '.T.'
      IF ( LSATOB      ) CLTYPO( 7) = '.T.'
      IF ( LSATGEO     ) CLTYPO( 8) = '.T.'
      IF ( LBUOY       ) CLTYPO( 9) = '.T.'
      IF ( LBATHY      ) CLTYPO(10) = '.T.'
      IF ( LTESAC      ) CLTYPO(11) = '.T.'
      IF ( LTEMP       ) CLTYPO(12) = '.T.'
      IF ( LTEMPSHIP   ) CLTYPO(13) = '.T.'
      IF ( LTEMPDROP   ) CLTYPO(14) = '.T.'
      IF ( LTEMPMOBIL  ) CLTYPO(15) = '.T.'
      IF ( LPILOT      ) CLTYPO(16) = '.T.'
      IF ( LPILOTSHIP  ) CLTYPO(17) = '.T.'
      IF ( LPILOTMOBIL ) CLTYPO(18) = '.T.'
      IF ( LSATEM      ) CLTYPO(19) = '.T.'
      IF ( LTOVS120    ) CLTYPO(20) = '.T.'
      IF ( LERS1UWI    ) CLTYPO(21) = '.T.'
C
         IF ( LZONEA ) THEN
            WRITE (CLIMP1(23:26),'(I4)') INT(ALANZA)
            WRITE (CLIMP1(27:29),'(I3)') MOD(NINT(ALANZA*100.),100)+100
            CLIMP1(27:27) = '.'
            WRITE (CLIMP2(23:26),'(I4)') INT(ALASZA)
            WRITE (CLIMP2(27:29),'(I3)') MOD(NINT(ALASZA*100.),100)+100
            CLIMP2(27:27) = '.'
            WRITE (CLIMP3(23:26),'(I4)') INT(ALOOZA)
            WRITE (CLIMP3(27:29),'(I3)') MOD(NINT(ALOOZA*100.),100)+100
            CLIMP3(27:27) = '.'
            WRITE (CLIMP4(23:26),'(I4)') INT(ALOEZA)
            WRITE (CLIMP4(27:29),'(I3)') MOD(NINT(ALOEZA*100.),100)+100
            CLIMP4(27:27) = '.'
            CLIMP5(20:20) = 'T'
         ELSE
            CLIMP1( 1:30) = CLBLAN
            CLIMP2( 1:30) = CLBLAN
            CLIMP3( 1:30) = CLBLAN
            CLIMP4( 1:30) = CLBLAN
         ENDIF
C
         IF ( LZONEB ) THEN
            WRITE (CLIMP1(53:56),'(I4)') INT(ALANZB)
            WRITE (CLIMP1(57:59),'(I3)') MOD(NINT(ALANZB*100.),100)+100
            CLIMP1(57:57) = '.'
            WRITE (CLIMP2(53:56),'(I4)') INT(ALASZB)
            WRITE (CLIMP2(58:59),'(I3)') MOD(NINT(ALASZB*100.),100)+100
            CLIMP2(57:57) = '.'
            WRITE (CLIMP3(53:56),'(I4)') INT(ALOOZB)
            WRITE (CLIMP3(58:59),'(I3)') MOD(NINT(ALOOZB*100.),100)+100
            CLIMP3(57:57) = '.'
            WRITE (CLIMP4(53:56),'(I4)') INT(ALOEZB)
            WRITE (CLIMP4(58:59),'(I3)') MOD(NINT(ALOEZB*100.),100)+100
            CLIMP4(57:57) = '.'
            CLIMP5(50:50) = 'T'
         ELSE
            CLIMP1(31:60) = CLBLAN
            CLIMP2(31:60) = CLBLAN
            CLIMP3(31:60) = CLBLAN
            CLIMP4(31:60) = CLBLAN
         ENDIF
C
         IF ( LZONEC ) THEN
            WRITE (CLIMP1(83:86),'(I4)') INT(ALANZC)
            WRITE (CLIMP1(87:89),'(I3)') MOD(NINT(ALANZC*100.),100)+100
            CLIMP1(87:87) = '.'
            WRITE (CLIMP2(83:86),'(I4)') INT(ALASZC)
            WRITE (CLIMP2(87:89),'(I3)') MOD(NINT(ALASZC*100.),100)+100
            CLIMP2(87:87) = '.'
            WRITE (CLIMP3(83:86),'(I4)') INT(ALOOZC)
            WRITE (CLIMP3(87:89),'(I3)') MOD(NINT(ALOOZC*100.),100)+100
            CLIMP3(87:87) = '.'
            WRITE (CLIMP4(83:86),'(I4)') INT(ALOEZC)
            WRITE (CLIMP4(87:89),'(I3)') MOD(NINT(ALOEZC*100.),100)+100
            CLIMP4(87:87) = '.'
            CLIMP5(80:80) = 'T'
         ELSE
            CLIMP1(61:90) = CLBLAN
            CLIMP2(61:90) = CLBLAN
            CLIMP3(61:90) = CLBLAN
            CLIMP4(61:90) = CLBLAN
         ENDIF
C
         IF ( LINCRE ) THEN
            NRESUPD  = 1
            NODEPT   = 0
            CLINCR   = '.T.'
C
            NLNRBI   = 1
            NLNRBC   = 0
            NLNRBR   = NRESUPD*(4+NODEPT) + 2
            NCMRBL   = NLNRBI + NLNRBR + NLNRBC
            NCMLBO   = NCMFBL + NCMRBL + NCMOBL
            NCMRBPIO = NRESUPD*(4+NODEPT) + NCMRBPIO
            NCMRBOE  = NRESUPD*(4+NODEPT) + NCMRBOE
         ELSE
            NRESUPD = 0
            NODEPT  = 0
            CLINCR  = '.F.'
         ENDIF
C
         IF ( LRH2Q ) THEN
            CLRH2Q  = '.T.'
         ELSE
            CLRH2Q  = '.F.'
         ENDIF
C
      IF ( LSYNOP      ) WRITE (CLNBOB( 1),'(I5)') NBSYNOP
      IF ( LSHIP       ) WRITE (CLNBOB( 2),'(I5)') NBSHIP
      IF ( LSYNOR      ) WRITE (CLNBOB( 3),'(I5)') NBSYNOR
      IF ( LAIREP      ) WRITE (CLNBOB( 4),'(I5)') NBAIREP
      IF ( LAMDAR      ) WRITE (CLNBOB( 5),'(I5)') NBAMDAR
      IF ( LACAR       ) WRITE (CLNBOB( 6),'(I5)') NBACAR
      IF ( LSATOB      ) WRITE (CLNBOB( 7),'(I5)') NBSATOB
      IF ( LSATGEO     ) WRITE (CLNBOB( 8),'(I5)') NBSATGEO
      IF ( LBUOY       ) WRITE (CLNBOB( 9),'(I5)') NBBUOY
      IF ( LBATHY      ) WRITE (CLNBOB(10),'(I5)') NBBATHY
      IF ( LTESAC      ) WRITE (CLNBOB(11),'(I5)') NBTESAC
      IF ( LTEMP       ) WRITE (CLNBOB(12),'(I5)') NBTEMP
      IF ( LTEMPSHIP   ) WRITE (CLNBOB(13),'(I5)') NBTEMPSHIP
      IF ( LTEMPDROP   ) WRITE (CLNBOB(14),'(I5)') NBTEMPDROP
      IF ( LTEMPMOBIL  ) WRITE (CLNBOB(15),'(I5)') NBTEMPMOBIL
      IF ( LPILOT      ) WRITE (CLNBOB(16),'(I5)') NBPILOT
      IF ( LPILOTSHIP  ) WRITE (CLNBOB(17),'(I5)') NBPILOTSHIP
      IF ( LPILOTMOBIL ) WRITE (CLNBOB(18),'(I5)') NBPILOTMOBIL
      IF ( LSATEM      ) WRITE (CLNBOB(19),'(I5)') NBSATEM
      IF ( LTOVS120    ) WRITE (CLNBOB(20),'(I5)') NBTOVS120
      IF ( LERS1UWI    ) WRITE (CLNBOB(21),'(I5)') NBERS1UWI
C
C-----------------------------------------------------------------------
C
C  Impressions
C  -----------
C
 300  CONTINUE
C
      WRITE (NULOUT,401) CLADAT,CLERESO,CDATDEB(1),CDATFIN(1),
     S                   CDATDEB(2),CDATFIN(2),CDATDEB(3),CDATFIN(3)
      WRITE (NULOUT,402)
      WRITE (NULOUT,403) (CLTYPO(J),J=1,21)
      WRITE (NULOUT,404) CLIMP5,CLIMP1,CLIMP2,CLIMP3,CLIMP4
      WRITE (NULOUT,405)
      WRITE (NULOUT,403) (CLNBOB(J),J=1,21)
      WRITE (NULOUT,411) CLRH2Q,CLINCR,NRESUPD,NODEPT,NINIT
C
C-----------------------------------------------------------------------
C
C  Formats
C  -------
C
 400  CONTINUE
C
 401  FORMAT(//,'     C O N S T I T U T I O N    D E S    F I C H I E ',
     S       'R S    D '' O B S E R V A T I O N S ',//,'              ',
     S       '            P O U R    A R P E G E   -   O U L A N ',///,
     S          '  Date demandee             : ',A20,/,
     S          '  Reseau demande            : ',A10,/,
     S          '  Fourchettes d''extraction  : ',A14,' - ',A14,/,
     S          '                              ',A14,' - ',A14,/,
     S          '                              ',A14,' - ',A14,/)
 402  FORMAT(/,'     Messages a extraires ')
 403  FORMAT(/'  SYNOP      : ',A5,'    SHIP        : ',A5,'    SYNOR ',
     S  '     : ',A5,/,'  AIREP      : ',A5,'    AMDAR       : ',A5,
     S  '    ACAR       : ',A5,/,'  SATOB      : ',A5,'    SATGEO     ',
     S  ' : ',A5,/,'  BUOY       : ',A5,'    BATHY       : ',A5,'    T',
     S  'ESAC      : ',A5,/,'  TEMP       : ',A5,'    TEMPSHIP    : ',
     S  A5,'    TEMPDROP   : ',A5,'    TEMPMOBIL  : ',A5,/,'  PILOT   ',
     S  '   : ',A5,'    PILOTSHIP   : ',A5,'    PILOTMOBIL : ',A5,/,
     S  '  SATEM      : ',A5,'    TOVS120     : ',A5,/,'  ERS1UWI    :',
     S  ' ',A5,/)
 404  FORMAT('     Zones geographiques de recherche ',//,
     S       A90,//,A90,/,A90,/,A90,/,A90,/)
 405  FORMAT(/,'     Nombres maximum de messages a extraire ')
 407  FORMAT(/,' Erreur de lecture sur la NAMELIST NADIRS ',/)
 408  FORMAT(/,' Fin du fichier des NAMELIST sans la NAMELIST NADIRS',/)
 409  FORMAT(/,' Erreur de lecture sur la NAMELIST NANBOB ',/)
 410  FORMAT(/,' Fin du fichier des NAMELIST sans la NAMELIST NANBOB',/)
 411  FORMAT(/,' LRH2Q  = ',A3,/,' LINCRE = ',A3,'     NRESUPD = ',I1,/,
     S       18X,'NODEPT  = ',I1,//,' NINIT  = ',I3,/)
C
C-----------------------------------------------------------------------
C
      RETURN
      END
