      SUBROUTINE SUSPECADM(KFILE,LDFIRST,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,
     &  PSPS,PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,PSPUB,PSPVB,LDINOR)


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NPPPSH   ,NULASE   ,NULASS   ,NBIAS
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NFLEV    ,NFLEVL   ,NFLEVG   ,NFPASS   ,NPROMA   ,
     &            NFLSUR   ,NMSMAX   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,
     &            NGPBLKS  ,LSPL     ,LSPI
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,NGPTOT   ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,VP00
      USE YOMLAP   , ONLY : NVALUE   ,RLAPDI
      USE YOMCST   , ONLY : RDAY
      USE YOMPHY0  , ONLY : LRDSPIL
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,N3DINI   ,
     &            NPROC    ,LRPOLE   ,LNHDYN   ,LELAM    ,LBLEND
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGC    , ONLY : GM
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,CFNFGI   ,CFNANI   ,NASPIO
      USE YEMOP    , ONLY : CEFNLSH
      USE YOMDYN   , ONLY : SITLAF   ,SIDPHI   ,NLOSP    ,TSTEP
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMMP    , ONLY : MYPROC   ,MYSETB   ,NSTRIN   ,NPTRLL   ,
     &            NBSETLEV ,NBSETSP
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMCT3   , ONLY : NSTEP
      USE YOMINI   , ONLY : LBIAS
      USE YEMDYN   , ONLY : TEFRCL

#ifdef DOC

!**** *SUSPECADM*  - Initialize the spectral fields from FA.
!           or Initialize the spectral fields of the ALADIN model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from
!           ARPEGE file or ALADIN files.

!**   Interface.
!     ----------
!        *CALL* *SUSPECADM(.....)*

!        Explicit arguments :
!        --------------------
!        LDFIRST : Logical equal to .TRUE. if initial data
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read
!               KFILE = 5 the CFNPL file is read
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABORT
!        CCHIEN
!        CHIEN
!        FACILE
!        FADIES
!        FAIRME
!        FAITOU
!        FALSIF
!        LFILAF
!        LFIMST
!        LFINFO
!        REESPESM
!        EREESPE
!        SPEREESM
!        ESPEREE
!        SPEUVSM
!        ESPUVVD
!        SUOZON

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud *ECMWF*
!        V. Ducrocq  *CNRM/GMAP*   METEO-FRANCE (for aladin version)
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC)
!        D. Giard : 93-08-24 new option KFILE=3
!        R. El Khatib : 95-01-31 new option KFILE=5
!        R. Bubnova:95-01-26 non hydrostatic variables
!        F. Bouttier95-04-25 liquid/solid water fields
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified : 95-12-15 J.Boutahar: read the NPPPSH unit file
!                                        in the second part of full-pos
!        Modified 95-12-22 by M.Hamrud    Change of ZREEL layout
!        Modified 96-02-01 A. Horanyi, reorganization of spectral arrays
!                                      for ALADIN
!        Modified 97-04-21 VALPARAISO group : remove of the split filess
!        Modified 97-04-25 VALPARAISO group : adaptation of spectral    
!                          blending for ALADIN from RADNOTI
!        Modified 97-11-04 A. Horanyi ALADIN data assimilation (putting the
!                             modifications of L. Dragulanescu and M. Siroka)
!                             and also some left overs from previous cycles
!        Modified 97-12-12 J.N. Thepaut : do not overwrite the frame of the guess
!                                         with the one from FULLPOS files.
!        Modified 98-01-07 C. Fischer : change ZUVR,ZREEL layout
!        Modified 98-01-12 P.Le Moigne : test of consistency of the date.
!     ----------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPSPD(:,:),PSPSVD(:,:)
      REAL PSPW  (:,:),PSPS  (:,:)
      REAL PSPSV (:,:,:)
      REAL PSPSP (:),PSPOR(:)
      REAL PSPUB (:),PSPVB(:)

! === END OF INTERFACE BLOCK ===


      REAL Z0SPSP,Z0SPSPBL
      REAL ZREEL(NGPTOT)
      REAL ZSPECG(NSPEC2G), ZSPECBUF(NSPEC2G+1)
      REAL ZSPEC(NSPEC2)
      REAL ZSPSP(NSPEC2+1)
      REAL ZSPU(NFLSUR,NSPEC2),ZSPV(NFLSUR,NSPEC2)
      REAL ZUVR(NGPTOT,NFLEVL)
      INTEGER IDATEF(11),IDATEFG(11)
      REAL ZGEMU(NDGSAG:NDGENG)
      REAL    Z2SINLA(NDGLG)
      CHARACTER*16 CLIDEN,CLLEC,CLBL
      CHARACTER*16 CLPAS
      CHARACTER*50 CLFNISH,CLFNISH1
      REAL ZPRFO3(0:NFLEVG),ZPRESI(0:NFLEVG),ZRDELP(NFLEVG)
      INTEGER ,ALLOCATABLE ::  ILONG(:)
      REAL ,ALLOCATABLE ::  ZSPECBLG(:),ZSPECBUFBL(:),ZSPECBL(:)
      REAL ,ALLOCATABLE ::  ZSPVORBL(:,:),ZSPDIVBL(:,:)
      REAL ,ALLOCATABLE ::  ZSPTBL(:,:),ZSPQBL(:,:)
      REAL ,ALLOCATABLE ::  ZSPPDBL(:,:),ZSPVDBL(:,:)
      REAL ,ALLOCATABLE ::  ZSPUBL(:,:),ZSPVBL(:,:)
      INTEGER I2NLOP(NDGLG),I2NOZP(NDGLG)
      INTEGER ISMAX(0:NSMAX),ISNAX(0:NMSMAX)
      CHARACTER*1 CCONF

#include "fcttim.h"

      INTERFACE
#include "espuvvd.h"
      END INTERFACE

!      -----------------------------------------------------------

!      ================================================================
!      Preliminary initialisations to avoid use of undefined variables.
      Z0SPSPBL=0.
!      ================================================================

      IF (.NOT.LELAM) LBLEND=.FALSE.

      IF (NFPASS.GT.0) ALLOCATE(ILONG(0:NFPASS))

      IF (LBLEND.AND.LELAM) THEN
        ALLOCATE(ZSPECBLG(1:NSPEC2G))
        ALLOCATE(ZSPECBUFBL(1:NSPEC2G+1))
        ALLOCATE(ZSPECBL(1:NSPEC2))
        ALLOCATE(ZSPVORBL(1:NFLSUR,1:NSPEC2))
        ALLOCATE(ZSPDIVBL(1:NFLSUR,1:NSPEC2))
        ALLOCATE(ZSPTBL(1:NFLSUR,1:NSPEC2))
        ALLOCATE(ZSPQBL(1:NFLSUR,1:NSPEC2))
        ALLOCATE(ZSPPDBL(1:NFLSUR,1:NSPEC2))
        ALLOCATE(ZSPVDBL(1:NFLSUR,1:NSPEC2))
        ALLOCATE(ZSPUBL(1:NFLSUR,1:NSPEC2))
        ALLOCATE(ZSPVBL(1:NFLSUR,1:NSPEC2))
      ENDIF

!*       1.    INITIALIZE SPECTRAL FIELDS FROM *FA* FILE AND SEND IT.
!              -----------------------------------------------------

      CALL SUARPIO(1)
      CALL FANMSG(0)

      CCONF='A'

!*       1.1   OPEN FILE (ONLY for NSTRIN PROCS).

      CLLEC='CADRE LECTURE   '
      CLBL='CADRE.STANDARD.E'

      IF (MYPROC.LE.NSTRIN) THEN

!*    Open the files of caracteristics of each fields (created by SPLITFA)

        IF (.NOT.LELAM) THEN

          IF (KFILE.EQ.0) THEN
            IUNTIN = NINISH
            CLFNISH=CFNISH
          ELSEIF (KFILE.EQ.1) THEN
            IUNTIN = NINMSH
            CLFNISH=CFNGSH
          ELSEIF (KFILE.EQ.2) THEN
            IUNTIN = NFGISH
            CLFNISH=CFNRF
          ELSEIF (KFILE.EQ.3) THEN
            IUNTIN = NBIAS
            CLFNISH=CFNBS
          ELSEIF (KFILE.EQ.5) THEN
            IUNTIN = NPPPSH
            CLFNISH=CFNPL
          ELSEIF (KFILE.EQ.6) THEN
            IUNTIN = NULASE
            CLFNISH=CFNFGI
          ELSEIF (KFILE.EQ.7) THEN
            IUNTIN = NULASS
            CLFNISH=CFNANI
          ELSE
            WRITE(*,'('' INVALID ARGUMENT TO SUSPEC, KFILE='',I3)')KFILE
            CALL ABOR1('SUSPECADM: ABOR1 CALLED')
          ENDIF

        ELSE   ! LELAM

          IF (LFPART2) THEN
            IUNTIN = NPPPSH
            CLFNISH=CFNPL
            WRITE(UNIT=NULOUT,FMT='(A)')
     &'           SPECTRAL INITIAL DATA TO BE READ FROM FILE  ',CLFNISH
          ELSEIF (LDFIRST.AND..NOT.LFPART2) THEN
            IUNTIN = NINISH
            CLFNISH=CFNISH
            IF (KFILE.EQ.1.AND.NCONF.NE.401.AND.NCONF.NE.501) THEN
              IUNTIN = NINMSH
              CLFNISH=CFNGSH
            ELSEIF (KFILE.EQ.2) THEN
              IUNTIN = NFGISH
              CLFNISH=CFNRF
            ENDIF             
            WRITE(UNIT=NULOUT,FMT='(A)')
     &'         SPECTRAL INITIAL DATA TO BE READ FROM FILE  ',CLFNISH
            IF (LBLEND) THEN
              IUNGIN=NFGISH
              CLFNISH1=CFNRF
              WRITE(UNIT=NULOUT,FMT='(A)')
     &         '     SPECTRAL GUESS DATA FOR BLENDING TO BE READ FROM 
     &  FILE  ',
     &         CLFNISH1
          ELSEIF (KFILE.EQ.3 .AND. .NOT.LFPART2) THEN
            IUNTIN = NBIAS
            CLFNISH=CFNBS
            WRITE(UNIT=NULOUT,FMT='(A)')
     &'         BIAS DATA FOR INCREMENTAL DFI TO BE READ FROM FILE  ',
     &                   CLFNISH
            ENDIF
          ELSEIF (.NOT.LFPART2) THEN
            IUNTIN = NINISH
            CLFNISH=CEFNLSH
            WRITE(UNIT=NULOUT,FMT='(A)')
     &'   SPECTRAL LATERAL BOUNDARY DATA TO BE READ FROM FILE  ',CLFNISH
          ELSE
            WRITE(*,'('' INVALID ARGUMENT TO SUSPEC, KFILE='',I3)')KFILE
            CALL ABOR1('SUSPECADM: ABOR1 CALLED')
          ENDIF

        ENDIF   ! .NOT.LELAM

!     WAIT UNTIL THE FILE CLFNISH EXIST. This part allows to execute
!     different applications in the same time without waiting that
!     the file CLFNISH exists.

        INQUIRE(FILE=TRIM(CLFNISH),EXIST=LLEXIST)

        INBARI=0

        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &                .TRUE.,1,1,INBARI,CLLEC)

        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF
        IF (LELAM.AND.LBLEND.AND.LDFIRST.AND..NOT.LFPART2) THEN
          LLBLEND=.TRUE.
          INQUIRE(FILE=CLFNISH1,EXIST=LLEXIST)
          IF (LLEXIST) THEN
            CALL FAITOU(IREP,IUNGIN,.TRUE.,CLFNISH1,'OLD',.TRUE.,
     &      .TRUE.,1,1,INBARI,CLBL)
          ELSE
            LLBLEND=.FALSE.
            WRITE(UNIT=NULOUT,FMT='(A)')
     &      'BUT NO GUESS FILE FOUND!!!==>BLENDING WONT BE DONE!!'
          ENDIF
        ENDIF

        IF (LELAM) THEN

!*       1.2   READ AND TEST SOME FIELD

          ZEPS=1.E-10
          DO J=1,NDGLG
            I2NLOP(J)=0.
            I2NOZP(J)=0.
            Z2SINLA(J)=0.
          ENDDO
          CALL CCHIEN(CLLEC,IUNTIN,0)

        ELSE   ! .NOT. LELAM

!*       1.2   READ AND TEST SOME FIELD

          ZEPS=1.E-10
          CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &     NDGLG,NDLON,NLOENG,NMENG,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,
     &     LRPOLE,NQUAD,0,NDGSAG,NDGENG,ZEPS,LLFICP,NULOUT)

        ENDIF   ! LELAM

!*       1.3   READ AND TEST FILE IDENT AND DATE

        CALL FADIES(IREP,IUNTIN,IDATEF)
        CALL FALSIF(IREP,IUNTIN,CLIDEN)
        IMOI=NMM(NINDAT)
        IF (CLIDEN(1:3).EQ.'CLI') THEN
          WRITE(NULOUT,*)
     &     ' YOU READ CLIMATOLOGIC FIELDS FOR THE MONTH : ',IDATEF(2)
          WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
          IF (IDATEF(2).NE.IMOI) THEN
            WRITE(NULOUT,*)
     &       ' DIFFERENCE OF DATE BETWEEN FILE AND MODEL'
            CALL ABOR1('SUSPECADM: ABOR1 CALLED')
          ENDIF
        ELSE
          WRITE(NULOUT,*) ' YOU READ FIELDS OF THE : ',IDATEF(3),' ',
     &     IDATEF(2),' ',IDATEF(1)
          WRITE(NULOUT,*)
     &     ' HOUR AND MINUTE : ',IDATEF(4),'  ',IDATEF(5)
          IF (IDATEF(6).EQ.1) THEN
            WRITE(NULOUT,*) ' TIME OF FORECAST IN HOURS : ',IDATEF(7)
          ELSEIF (IDATEF(6).EQ.2) THEN
            WRITE(NULOUT,*) ' TIME OF FORECAST IN DAYS : ',IDATEF(7)
          ELSE
            WRITE(NULOUT,*) ' ILLEGAL VALUE FOR IDATEF(6) : ',
     &       IDATEF(6)
            CALL ABOR1('SUSPECADM: ABOR1 CALLED')
          ENDIF

          IAN=NCCAA(NINDAT)
          IJOUR=NDD(NINDAT)
          ISSS=IDATEF(7)*3600+IDATEF(4)*3600+IDATEF(5)*60
          ZFTIME=RTIME(IDATEF(1),IDATEF(2),IDATEF(3),ISSS          )
          ZMTIME=RTIME(IAN      ,IMOI     ,IJOUR    ,NSSSSS        )

          IF (LELAM) THEN
            IF (LDFIRST) THEN

              WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',
     &         IMOI,' ',IAN
              WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
              WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
              IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
                WRITE(NULOUT,*)
     &           ' DATE INCONSISTENCY BETWEEN FILE AND MODEL'
                CALL ABOR1('SUSPECASM: ABOR1 CALLED')
              ENDIF
            ELSE
              ISTEP=MAX(NSTEP,0)
              IF ( .NOT. LBIAS ) ZMTIME=ZMTIME+ISTEP*TSTEP+TEFRCL
              IF (NSTEP.GT.0) THEN
                ZMTIME1=ZMTIME
              ELSE
                ZMTIME1=ZMTIME-TEFRCL
              ENDIF
              IF ((ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.)
     &           .AND. (ZMTIME1.GT.ZFTIME+1800..OR.ZMTIME1.LE.
     &           ZFTIME-1800.)) THEN
                WRITE(NULOUT,*) 'DATE INCOHERENCE BETW. LBC FILE AND
     &          MODEL'
                WRITE(NULOUT,*) 'DATE of LBC: ',IDATEF(1),IDATEF(2),
     &           IDATEF(3)
                WRITE(NULOUT,*) 'DATE of MODEL:',IAN,IMOI,IJOUR,
     &           NSSSSS,' +'
                WRITE(NULOUT,*)  ISTEP,' steps'
                WRITE(NULOUT,*) 'DIFFER. SHOULD BE 1 LBC RANGE!!!'
                CALL ABOR1('DATE OF LBC AND MODEL ARE NOT THE SAME')
              ENDIF
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' DATE OF THE MODEL : ',IJOUR,' ',
     &       IMOI,' ',IAN
            WRITE(NULOUT,*) ' SECONDS IN THE DAY :',NSSSSS
            WRITE(NULOUT,*) ' IN HOUR         :',NCTH(NSSSSS)
            IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
              WRITE(NULOUT,*)
     &         ' DATE INCONSISTENCY BETWEEN FILE AND MODEL'
               CALL ABOR1('SUSPECASM: ABOR1 CALLED')
            ENDIF
          ENDIF

        ENDIF
        IF (LELAM.AND.LDFIRST.AND.
     &     .NOT.LFPART2.AND.LBLEND.AND.LLBLEND) THEN
          CALL FADIES(IREP,IUNGIN,IDATEFG)
          ISSS=IDATEFG(7)*3600+IDATEFG(4)*3600+IDATEFG(5)*60
          ZFTIME=RTIME(IDATEFG(1),IDATEFG(2),IDATEFG(3),ISSS      )
          IF (ZMTIME.GT.ZFTIME+1800..OR.ZMTIME.LE.ZFTIME-1800.) THEN
            WRITE(NULOUT,*) 'DATE INCOH. BETW. GUESS FILE AND MODEL'
!            CALL ABOR1('DATE OF GUESS AND MODEL ARE INCOHERENT')
            WRITE(NULOUT,*) 'BLENDING IS NOT PERFORMED'
            LLBLEND=.FALSE.
          ENDIF
        ENDIF
        IF (NCONF.EQ.701.AND.KFILE.NE.6.AND.KFILE.NE.7) THEN
          IF (CLIDEN(1:3).EQ.'CLI') THEN
            NTYPGU=2
          ELSEIF (CLIDEN(1:3).EQ.'ARP') THEN
            NTYPGU=3
          ELSEIF (CLIDEN(1:3).EQ.'EME') THEN
            NTYPGU=4
          ELSEIF (CLIDEN(1:3).EQ.'CEP') THEN
            NTYPGU=5
          ELSE
            NTYPGU=1
            WRITE(UNIT=NULOUT,FMT='(2A)')
     &       ' IDENTIFICATION TYPE UNKNOWN : CLIDEN  : ',CLIDEN
          ENDIF
          NDATGU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
          NRESGU=IDATEF(4)*100+IDATEF(5)
          IF (IDATEF(9).EQ.10.OR.IDATEF(9).EQ.0) THEN
            IF (IDATEF(7).EQ.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A)')
     &         ' THE GUESS IS AN UN-INITIALIZED ANALYSIS     '
              NECHGU=0
            ELSE
              NECHGU=IDATEF(7)
            ENDIF
          ELSEIF (IDATEF(9).EQ.1) THEN
            IF (IDATEF(7).NE.0) THEN
              WRITE(UNIT=NULOUT,FMT='(A)')
     &         ' INCONSISTENT, WE HAVE AN ANALYSIS           '
              CALL ABOR1('SUSPECADM: ABOR1 CALLED')
            ENDIF
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       ' THE GUESS IS AN INITIALIZED ANALYSIS     '
            NECHGU=0
          ELSE
            CALL ABOR1('SUSPECADM: ABOR1 CALLED')
          ENDIF
        ENDIF

      ENDIF    ! (MYPROC.LE.NSTRIN)

      LLREADBL=
     & LELAM.AND.LDFIRST.AND..NOT.LFPART2.AND.LBLEND.AND.LLBLEND
      LLNOREA=.FALSE.

      IF (LELAM) CALL ELLIPS(NSMAX,NMSMAX,ISNAX,ISMAX)

!*       1.4   READ 2 D FIELDS

      INUM = 0

      IF(LDINOR) THEN
        INUM = INUM+1
        IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
          CALL FACILE(IREP,IUNTIN,'SPECSURF',1,
     &                'GEOPOTENTIEL',ZSPECG,.TRUE.)

          IF (.NOT.LELAM) THEN
            IND=0
            DO JN=0,NSMAX
              DO JM=-JN,JN
                IM = ABS(JM)
                IF (JM.LT.0) THEN
                  ISP = NDIM0G(IM)+(JN-IM)*2+1
                ELSE
                  ISP = NDIM0G(IM)+(JN-IM)*2
                ENDIF
                IND=IND+1
                ZSPECBUF(ISP)=ZSPECG(IND)
                IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
              ENDDO
            ENDDO

          ELSE   ! LELAM

            IND=0
            DO JN=0,NSMAX
              DO JM=0,ISMAX(JN)
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                ENDDO
              ENDDO
            ENDDO
          ENDIF   ! .NOT.LELAM

          CALL DISSPEC(INUM,0,0,NSPEC2G,ZSPECBUF,LLNOREA)
          IF (NBSETSP.EQ.MYSETB) THEN
            I=0
            DO JSP=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
              I=I+1
              PSPOR(I)=ZSPECBUF(JSP)
            ENDDO
          ENDIF
        ENDIF
      ENDIF    ! LDINOR

      IF (N3DINI.EQ.0) THEN
        INUM = INUM+1
        IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
          CALL FACILE(IREP,IUNTIN,'SURF',1,'PRESSION',ZSPECG,.TRUE.)
          Z0SPSP=ZSPECG(1)
          IF (LLREADBL) THEN
            CALL FACILE(IREP,IUNGIN,'SURF',1,'PRESSION',ZSPECBLG,.TRUE.)
            Z0SPSPBL=ZSPECBLG(1)
          ENDIF
          IF (.NOT.LELAM) THEN
            IND=0
            DO JN=0,NSMAX
              DO JM=-JN,JN
                IM = ABS(JM)
                IF (JM.LT.0) THEN
                  ISP = NDIM0G(IM)+(JN-IM)*2+1
                ELSE
                  ISP = NDIM0G(IM)+(JN-IM)*2
                ENDIF
                IND=IND+1
                ZSPECBUF(ISP)=ZSPECG(IND)
                IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
              ENDDO
            ENDDO
            ZSPECBUF(NSPEC2G+1)=Z0SPSP
          ELSE   ! LELAM
            IND=0
            DO JN=0,NSMAX
              DO JM=0,ISMAX(JN)
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                ENDDO
              ENDDO
            ENDDO
            ZSPECBUF(NSPEC2G+1)=Z0SPSP
            IF (LLREADBL) THEN
              IND=0
              DO JN=0,NSMAX
                DO JM=0,ISMAX(JN)
                  DO IFTM=0,3
                    ISP=NDIM0G(JM)+4*JN+IFTM
                    IND=IND+1
                    ZSPECBUFBL(ISP)=ZSPECBLG(IND)
                  ENDDO
                ENDDO
              ENDDO
              ZSPECBUFBL(NSPEC2G+1)=Z0SPSPBL
            ENDIF
          ENDIF   ! LELAM

          CALL DISSPEC0(INUM,0,0,NSPEC2G+1,ZSPECBUF,LLNOREA)
          IF (NBSETSP.EQ.MYSETB) THEN
            I=0
            DO JSP=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
              I=I+1
              PSPSP(I)=ZSPECBUF(JSP)
            ENDDO
          ENDIF
          IF (LLREADBL) THEN
            CALL DISSPEC0(INUM,0,0,NSPEC2G+1,ZSPECBUFBL,LLREADBL)
            IF (NBSETSP.EQ.MYSETB) THEN
              I=0
              DO JSP=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                ZSPECBL(I)=ZSPECBUFBL(JSP)
              ENDDO
            ENDIF
          ENDIF !  LLREADBL
        ENDIF
      ENDIF    ! N3DINI.EQ.0


!*       1.5   READ 3 D FIELDS

      DO JLEV=1,NFLEVG

        IBSET=NBSETLEV(JLEV)
        ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1

        IF (LELAM) THEN
          INUM = INUM+1
          IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
            CALL FACILE(IREP,IUNTIN,'S',JLEV,'WIND.U.PHYS',
     &                  ZSPECG,.TRUE.)
            IND=0
            DO JN=0,NSMAX
              DO JM=0,ISMAX(JN)
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                ENDDO
              ENDDO
            ENDDO
            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                ZSPU(ILOCLV,I)=ZSPECBUF(JSE)
              ENDDO
            ENDIF
            IF (LLREADBL) THEN
              CALL FACILE(IREP,IUNTIN,'S',JLEV,'WIND.U.PHYS',
     &         ZSPECBLG,.TRUE.)
              IND=0
              DO JN=0,NSMAX
                DO JM=0,ISMAX(JN)
                  DO IFTM=0,3
                    ISP=NDIM0G(JM)+4*JN+IFTM
                    IND=IND+1
                    ZSPECBUFBL(ISP)=ZSPECBLG(IND)
                  ENDDO
                ENDDO
              ENDDO
              CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUFBL,LLREADBL)
              IF (IBSET.EQ.MYSETB) THEN
                I=0
                DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                  I=I+1
                  ZSPUBL(ILOCLV,I)=ZSPECBUFBL(JSE)
                ENDDO
              ENDIF
            ENDIF  ! LLREADBL
          ENDIF

          INUM = INUM+1
          IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
            CALL FACILE(IREP,IUNTIN,'S',JLEV,'WIND.V.PHYS',
     &                  ZSPECG,.TRUE.)
            IND=0
            DO JN=0,NSMAX
              DO JM=0,ISMAX(JN)
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                ENDDO
              ENDDO
            ENDDO
            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                ZSPV(ILOCLV,I)=ZSPECBUF(JSE)
              ENDDO
            ENDIF
            IF (LLREADBL) THEN
              CALL FACILE(IREP,IUNTIN,'S',JLEV,'WIND.V.PHYS',
     &         ZSPECBLG,.TRUE.)
              IND=0
              DO JN=0,NSMAX
                DO JM=0,ISMAX(JN)
                  DO IFTM=0,3
                    ISP=NDIM0G(JM)+4*JN+IFTM
                    IND=IND+1
                    ZSPECBUFBL(ISP)=ZSPECBLG(IND)
                  ENDDO
                ENDDO
              ENDDO
              CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUFBL,LLREADBL)
              IF (IBSET.EQ.MYSETB) THEN
                I=0
                DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                  I=I+1
                  ZSPVBL(ILOCLV,I)=ZSPECBUFBL(JSE)
                ENDDO
              ENDIF
            ENDIF  ! LLREADBL
          ENDIF

        ELSE   ! .NOT. LELAM

          INUM = INUM+1
          IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
            CALL FACILE(IREP,IUNTIN,'S',JLEV,'FONC.COURANT',
     &                  ZSPECG,.TRUE.)
            IND=0
            DO JN=0,NSMAX
              DO JM=-JN,JN
                IM = ABS(JM)
                IF (JM.LT.0) THEN
                  ISP = NDIM0G(IM)+(JN-IM)*2+1
                ELSE
                  ISP = NDIM0G(IM)+(JN-IM)*2
                ENDIF
                IND=IND+1
                ZSPECBUF(ISP)=ZSPECG(IND)
                IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
              ENDDO
            ENDDO
            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSP=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                PSPVOR(ILOCLV,I)=ZSPECBUF(JSP)*RLAPDI(NVALUE(I))
              ENDDO
            ENDIF
          ENDIF

          INUM = INUM+1
          IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
            CALL FACILE(IREP,IUNTIN,'S',JLEV,'POT.VITESSE',
     &                  ZSPECG,.TRUE.)
            IND=0
            DO JN=0,NSMAX
              DO JM=-JN,JN
                IM = ABS(JM)
                IF (JM.LT.0) THEN
                  ISP = NDIM0G(IM)+(JN-IM)*2+1
                ELSE
                  ISP = NDIM0G(IM)+(JN-IM)*2
                ENDIF
                IND=IND+1
                ZSPECBUF(ISP)=ZSPECG(IND)
                IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
              ENDDO
            ENDDO
            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSP=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                PSPDIV(ILOCLV,I)=ZSPECBUF(JSP)*RLAPDI(NVALUE(I))
              ENDDO
            ENDIF
          ENDIF
        ENDIF   ! LELAM

        INUM = INUM+1
        IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
          CALL FACILE(IREP,IUNTIN,'S',JLEV,'TEMPERATURE',
     &                ZSPECG,.TRUE.)

          IF (.NOT.LELAM) THEN

            IND=0
            DO JN=0,NSMAX
              DO JM=-JN,JN
                IM = ABS(JM)
                IF (JM.LT.0) THEN
                  ISP = NDIM0G(IM)+(JN-IM)*2+1
                ELSE
                  ISP = NDIM0G(IM)+(JN-IM)*2
                ENDIF
                IND=IND+1
                ZSPECBUF(ISP)=ZSPECG(IND)
                IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
              ENDDO
            ENDDO
          ELSE   ! LELAM
            IND=0
            DO JN=0,NSMAX
              DO JM=0,ISMAX(JN)
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                ENDDO
              ENDDO
            ENDDO
            IF (LLREADBL) THEN
              CALL FACILE(IREP,IUNGIN,'S',JLEV,'TEMPERATURE',
     &                    ZSPECBLG,.TRUE.)
              IND=0
              DO JN=0,NSMAX
                DO JM=0,ISMAX(JN)
                  DO IFTM=0,3
                    ISP=NDIM0G(JM)+4*JN+IFTM
                    IND=IND+1
                    ZSPECBUFBL(ISP)=ZSPECBLG(IND)
                  ENDDO
                ENDDO
              ENDDO
            ENDIF  ! LLREADBL
          ENDIF   ! .NOT. LELAM

          CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
          IF (IBSET.EQ.MYSETB) THEN
            I=0
            DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
              I=I+1
              PSPT(ILOCLV,I)=ZSPECBUF(JSE)
            ENDDO
          ENDIF
          IF (LLREADBL) THEN
            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUFBL,LLREADBL)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                ZSPTBL(ILOCLV,I)=ZSPECBUFBL(JSE)
              ENDDO
            ENDIF
          ENDIF  ! LLREADBL
        ENDIF

        INUM = INUM+1
        IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
          CALL FACILE(IREP,IUNTIN,'S',JLEV,'HUMI.SPECIFIQUE',
     &                ZSPECG,.TRUE.)
          IF (.NOT.LELAM) THEN
            IND=0
            DO JN=0,NSMAX
              DO JM=-JN,JN
                IM = ABS(JM)
                IF (JM.LT.0) THEN
                  ISP = NDIM0G(IM)+(JN-IM)*2+1
                ELSE
                  ISP = NDIM0G(IM)+(JN-IM)*2
                ENDIF
                IND=IND+1
                ZSPECBUF(ISP)=ZSPECG(IND)
                IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
              ENDDO
            ENDDO
          ELSE   ! LELAM
            IND=0
            DO JN=0,NSMAX
              DO JM=0,ISMAX(JN)
                DO IFTM=0,3
                  ISP=NDIM0G(JM)+4*JN+IFTM
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                ENDDO
              ENDDO
            ENDDO
            IF (LLREADBL) THEN
              CALL FACILE(IREP,IUNTIN,'S',JLEV,'HUMI.SPECIFIQUE',
     &                    ZSPECBLG,.TRUE.)
              IND=0
              DO JN=0,NSMAX
                DO JM=0,ISMAX(JN)
                  DO IFTM=0,3
                    ISP=NDIM0G(JM)+4*JN+IFTM
                    IND=IND+1
                    ZSPECBUFBL(ISP)=ZSPECBLG(IND)
                  ENDDO
                ENDDO
              ENDDO
            ENDIF  ! LLREADBL
          ENDIF   ! .NOT. LELAM

          CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
          IF (IBSET.EQ.MYSETB) THEN
            I=0
            DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
              I=I+1
              PSPQ(ILOCLV,I)=ZSPECBUF(JSE)
            ENDDO
          ENDIF
          IF (LLREADBL) THEN
            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUFBL,LLREADBL)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                ZSPQBL(ILOCLV,I)=ZSPECBUFBL(JSE)
              ENDDO
            ENDIF
          ENDIF  ! LLREADBL
        ENDIF

        IF(LNHDYN) THEN
          INUM = INUM+1
          IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
            CALL FACILE(IREP,IUNTIN,'S',JLEV,'PRESS.DEPARTURE',
     &                  ZSPECG,.TRUE.)
            IF (.NOT.LELAM) THEN
              IND=0
              DO JN=0,NSMAX
                DO JM=-JN,JN
                  IM = ABS(JM)
                  IF (JM.LT.0) THEN
                    ISP = NDIM0G(IM)+(JN-IM)*2+1
                  ELSE
                    ISP = NDIM0G(IM)+(JN-IM)*2
                  ENDIF
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                  IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
                ENDDO
              ENDDO
            ELSE   ! LELAM
              IND=0
              DO JN=0,NSMAX
                DO JM=0,ISMAX(JN)
                  DO IFTM=0,3
                    ISP=NDIM0G(JM)+4*JN+IFTM
                    IND=IND+1
                    ZSPECBUF(ISP)=ZSPECG(IND)
                  ENDDO
                ENDDO
              ENDDO
              IF (LLREADBL) THEN
                CALL FACILE(IREP,IUNTIN,'S',JLEV,'PRESS.DEPARTURE',
     &                      ZSPECBLG,.TRUE.)
                IND=0
                DO JN=0,NSMAX
                  DO JM=0,ISMAX(JN)
                    DO IFTM=0,3
                      ISP=NDIM0G(JM)+4*JN+IFTM
                      IND=IND+1
                      ZSPECBUFBL(ISP)=ZSPECBLG(IND)
                    ENDDO
                  ENDDO
                ENDDO
              ENDIF  ! LLREADBL
            ENDIF   ! .NOT. LELAM

            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                PSPSPD(ILOCLV,I)=ZSPECBUF(JSE)/SITLAF(JLEV)
              ENDDO
            ENDIF
            IF (LLREADBL) THEN
              CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUFBL,LLREADBL)
              IF (IBSET.EQ.MYSETB) THEN
                I=0
                DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                  I=I+1
                  ZSPPDBL(ILOCLV,I)=ZSPECBUF(JSE)/SITLAF(JLEV)
                ENDDO
              ENDIF
            ENDIF  ! LLREADBL
          ENDIF ! NASPIO

          INUM = INUM+1
          IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
            CALL FACILE(IREP,IUNTIN,'S',JLEV,'VERTIC.DIVERGENC',
     &                  ZSPECG,.TRUE.)

            IF (.NOT.LELAM) THEN

              IND=0
              DO JN=0,NSMAX
                DO JM=-JN,JN
                  IM = ABS(JM)
                  IF (JM.LT.0) THEN
                    ISP = NDIM0G(IM)+(JN-IM)*2+1
                  ELSE
                    ISP = NDIM0G(IM)+(JN-IM)*2
                  ENDIF
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                  IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
                ENDDO
              ENDDO
            ELSE   ! LELAM
              IND=0
              DO JN=0,NSMAX
                DO JM=0,ISMAX(JN)
                  DO IFTM=0,3
                    ISP=NDIM0G(JM)+4*JN+IFTM
                    IND=IND+1
                    ZSPECBUF(ISP)=ZSPECG(IND)
                  ENDDO
                ENDDO
              ENDDO
              IF (LLREADBL) THEN
                CALL FACILE(IREP,IUNTIN,'S',JLEV,'VERTIC.DIVERGENC',
     &                     ZSPECBLG,.TRUE.)
                IND=0
                DO JN=0,NSMAX
                  DO JM=0,ISMAX(JN)
                    DO IFTM=0,3
                      ISP=NDIM0G(JM)+4*JN+IFTM
                      IND=IND+1
                      ZSPECBUFBL(ISP)=ZSPECBLG(IND)
                    ENDDO
                  ENDDO
                ENDDO
              ENDIF  ! LLREADBL
            ENDIF   ! .NOT. LELAM

            CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
            IF (IBSET.EQ.MYSETB) THEN
              I=0
              DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                I=I+1
                PSPSVD(ILOCLV,I)=ZSPECBUF(JSE)/SIDPHI(JLEV)
              ENDDO
            ENDIF
            IF (LLREADBL) THEN
              CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUFBL,LLREADBL)
              IF (IBSET.EQ.MYSETB) THEN
                I=0
                DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                  I=I+1
                  ZSPVDBL(ILOCLV,I)=ZSPECBUF(JSE)/SIDPHI(JLEV)
                ENDDO
              ENDIF
            ENDIF  ! LLREADBL

          ENDIF ! NASPIO

        ENDIF    ! LNHDYN

      ENDDO


!*        1.6   ADDITIONAL INITIALIZATION OF TRACERS


      IF (.NOT.LELAM) THEN

        IF (MYPROC.EQ.1) THEN
          DO JVAR=1,NFPASS
            WRITE(UNIT=CLPAS,FMT='(''S001SCALAIRE.'',I3.3)') JVAR
            CALL LFINFO(IREP,IUNTIN,CLPAS,ILONG(JVAR),IPOSEX)

            IF (ILONG(JVAR).EQ.0) THEN   ! PROFILING

              WRITE(NULOUT,*) ' WARNING !!! BE CAREFULL !!!'
              WRITE(NULOUT,*) ' THE FILE DOES NOT CONTAIN ',CLPAS
              WRITE(NULOUT,*) ' IT IS THUS INITIALIZED BY A PROFILE '
     &        ,' CLIM O3 M ON THE FIRST SPECTRAL COEF.   '
!JPH          ZPRESI(0)=VP00*VETAH(0)
!JPH          DO JLEV=1,NFLEVG
!JPH            ZPRESI(JLEV)=VP00*VETAH(JLEV)
!JPH            ZRDELP(JLEV)=1./VP00/(VETAH(JLEV)-VETAH(JLEV-1))
!JPH          ENDDO
!JPH          CALL SUOZON (1,1,1,NFLEVG,ZPRFO3,.FALSE.,ZPRESI,ZRDELP)
!JPH          ISEFRE=(NSMAX+1)*(NSMAX+1)
!JPH           ISEFRE=NSPNSUM(NFILTM)
!JPH          DO JLEV=1,NFLEVG
!JPH            PSPSV(JLEV,1,JVAR) = ZPRFO3(JLEV)
!JPH            DO JSE=2,MIN(NSEFRE,ISEFRE)
!JPH              PSPSV(JLEV,NSPINDX(JSE),JVAR) = 0.
!JPH            ENDDO
!JPH          ENDDO
            ENDIF
          ENDDO
        ENDIF

        DO JVAR=1,NFPASS
          WRITE(UNIT=CLPAS,FMT='(''SCALAIRE.'',I3.3)') JVAR
          DO JLEV=1,NFLEVG
            IBSET=NBSETLEV(JLEV)
            ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
            INUM = INUM+1
            IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
              CALL FACILE(IREP,IUNTIN,'S',JLEV,CLPAS,ZSPECG,.TRUE.)
              IND=0
              DO JN=0,NSMAX
                DO JM=-JN,JN
                  IM = ABS(JM)
                  IF (JM.LT.0) THEN
                    ISP = NDIM0G(IM)+(JN-IM)*2+1
                  ELSE
                    ISP = NDIM0G(IM)+(JN-IM)*2
                  ENDIF
                  IND=IND+1
                  ZSPECBUF(ISP)=ZSPECG(IND)
                  IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
                ENDDO
              ENDDO

              CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
              IF (IBSET.EQ.MYSETB) THEN
                I=0
                DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                  I=I+1
                  PSPSV(ILOCLV,I,JVAR)=ZSPECBUF(JSE)
                ENDDO
              ENDIF
            ENDIF
          ENDDO   ! JLEV
        ENDDO     ! JVAR

      ENDIF   ! .NOT. LELAM


!*       1.7   LIQUID WATER
      IF(LSPL) THEN
        IF(MYPROC.LE.NSTRIN) THEN
          CALL LFINFO(IREP,IUNTIN,'S001EAU.LIQUIDE ',
     &     ILENG,IPOSEX)
          DO JLEV=1,NFLEVG
            IBSET=NBSETLEV(JLEV)
            ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
            INUM = INUM+1
            IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
              IF(LRDSPIL.AND.ILENG.GT.0)THEN
                CALL FACILE(IREP,IUNTIN,'S',JLEV,'EAU.LIQUIDE    ',
     &           ZSPECG,.TRUE.)
                IF (.NOT.LELAM) THEN
                  IND=0
                  DO JN=0,NSMAX
                    DO JM=-JN,JN
                      IM = ABS(JM)
                      IF (JM.LT.0) THEN
                        ISP = NDIM0G(IM)+(JN-IM)*2+1
                      ELSE
                        ISP = NDIM0G(IM)+(JN-IM)*2
                      ENDIF
                      IND=IND+1
                      ZSPECBUF(ISP)=ZSPECG(IND)
                      IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
                    ENDDO
                  ENDDO

                ELSE   ! LELAM

                  IND=0
                  DO JN=0,NSMAX
                    DO JM=0,ISMAX(JN)
                      DO IFTM=0,3
                        ISP=NDIM0G(JM)+4*JN+IFTM
                        IND=IND+1
                        ZSPECBUF(ISP)=ZSPECG(IND)
                      ENDDO
                    ENDDO
                  ENDDO

                ENDIF   ! .NOT. LELAM
              ELSE      ! (LRDSPIL.AND.ILENG.GT.0)
                ZSPECBUF=0.
              ENDIF

              CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
              IF (IBSET.EQ.MYSETB) THEN
                I=0
                DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                  I=I+1
                  PSPW(ILOCLV,I)=ZSPECBUF(JSE)
                ENDDO
              ENDIF
            ENDIF !NASPIO
          ENDDO   ! JLEV
        ENDIF     ! MYPROC.LE.NSTRIN
      ENDIF       ! LSPL

!*       1.8   ICE

      IF (LSPI) THEN
        IF(MYPROC.LE.NSTRIN) THEN
          CALL LFINFO(IREP,IUNTIN,'S001EAU.SOLIDE  ',
     &                ILENG,IPOSEX)
          DO JLEV=1,NFLEVG
            IBSET=NBSETLEV(JLEV)
            ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
            INUM = INUM+1
            IF (NASPIO(1,INUM).EQ.MYPROC) THEN   ! READ AND SEND
              IF(LRDSPIL.AND.ILENG.GT.0)THEN
                CALL FACILE(IREP,IUNTIN,'S',JLEV,'EAU.SOLIDE     ',
     &                      ZSPECG,.TRUE.)
                IF (.NOT.LELAM) THEN
                  IND=0
                  DO JN=0,NSMAX
                    DO JM=-JN,JN
                      IM = ABS(JM)
                      IF (JM.LT.0) THEN
                        ISP = NDIM0G(IM)+(JN-IM)*2+1
                      ELSE
                        ISP = NDIM0G(IM)+(JN-IM)*2
                      ENDIF
                      IND=IND+1
                      ZSPECBUF(ISP)=ZSPECG(IND)
                      IF (JM.EQ.0) ZSPECBUF(ISP+1)=0.0
                    ENDDO
                  ENDDO
                ELSE   ! LELAM
                  IND=0
                  DO JN=0,NSMAX
                    DO JM=0,ISMAX(JN)
                      DO IFTM=0,3
                        ISP=NDIM0G(JM)+4*JN+IFTM
                        IND=IND+1
                        ZSPECBUF(ISP)=ZSPECG(IND)
                      ENDDO
                    ENDDO
                  ENDDO
                ENDIF   ! .NOT. LELAM
              ELSE      ! (LRDSPIL.AND.ILENG.GT.0)
                ZSPECBUF=0.
              ENDIF

              CALL DISSPEC(INUM,0,JLEV,NSPEC2G,ZSPECBUF,LLNOREA)
              IF (IBSET.EQ.MYSETB) THEN
                I=0
                DO JSE=NPOSSP(MYPROC),NPOSSP(MYPROC+1)-1
                  I=I+1
                  PSPW(ILOCLV,I)=ZSPECBUF(JSE)
                ENDDO
              ENDIF
            ENDIF
          ENDDO   ! JLEV
        ENDIF     ! MYPROC.LE.NSTRIN
      ENDIF   ! LSPI


!*       1.9   CLOSE FILE
      IF (MYPROC.LE.NSTRIN) THEN
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF



!**** PART FOR RECEIVING THE FIELDS

      INUM = 0

      IF(LDINOR) THEN    ! SPECSURF GEOPOTENTIEL
        INUM = INUM+1
        IF (NASPIO(1,INUM).NE.MYPROC) THEN
          IF (NBSETSP.EQ.MYSETB) THEN
            CALL DISSPEC(INUM,1,0,NSPEC2,PSPOR,LLNOREA)
          ENDIF
        ENDIF
      ENDIF

      IF (N3DINI.EQ.0) THEN    ! SURF PRESSION
        INUM = INUM+1
        IF (NASPIO(1,INUM).NE.MYPROC) THEN
          IF (NBSETSP.EQ.MYSETB) THEN
            CALL DISSPEC0(INUM,1,0,NSPEC2+1,ZSPSP,LLNOREA)
            PSPSP(1:NSPEC2)=ZSPSP(1:NSPEC2)
            Z0SPSP=ZSPSP(NSPEC2+1)
            IF (LLREADBL) THEN
              CALL DISSPEC0(INUM,1,0,NSPEC2+1,ZSPSP,LLREADBL)
              ZSPECBL(1:NSPEC2)=ZSPSP(1:NSPEC2)
              Z0SPSPBL=ZSPSP(NSPEC2+1)
            ENDIF ! LLREADBL
          ENDIF
        ENDIF
      ENDIF

!*    RECV 3 D FIELDS

      DO JLEV=1,NFLEVG

        IBSET=NBSETLEV(JLEV)
        ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1

        IF (LELAM) THEN
          INUM = INUM+1   ! S. WIND.U.PHYS
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                ZSPU(ILOCLV,JSP) = ZSPEC(JSP)
              ENDDO
              IF (LLREADBL) THEN
                CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLREADBL)
                DO JSP=1,NSPEC2
                  ZSPUBL(ILOCLV,JSP) = ZSPEC(JSP)
                ENDDO
              ENDIF ! LLREADBL
            ENDIF
          ENDIF

          INUM = INUM+1   ! S. WIND.V.PHYS
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                ZSPV(ILOCLV,JSP) = ZSPEC(JSP)
              ENDDO
              IF (LLREADBL) THEN
                CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLREADBL)
                DO JSP=1,NSPEC2
                  ZSPVBL(ILOCLV,JSP) = ZSPEC(JSP)
                ENDDO
              ENDIF ! LLREADBL
            ENDIF
          ENDIF

        ELSE   ! .NOT. LELAM

          INUM = INUM+1   ! S. FONC.COURANT
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                PSPVOR(ILOCLV,JSP) = ZSPEC(JSP)*RLAPDI(NVALUE(JSP))
              ENDDO
            ENDIF
          ENDIF

          INUM = INUM+1   ! S. POT.VITESSE
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                PSPDIV(ILOCLV,JSP) = ZSPEC(JSP)*RLAPDI(NVALUE(JSP))
              ENDDO
            ENDIF
          ENDIF

        ENDIF   ! LELAM

        INUM = INUM+1   ! S. TEMPERATURE
        IF (NASPIO(1,INUM).NE.MYPROC) THEN
          IF (IBSET.EQ.MYSETB) THEN
            CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
            DO JSP=1,NSPEC2
              PSPT(ILOCLV,JSP) = ZSPEC(JSP)
            ENDDO
            IF (LLREADBL) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLREADBL)
              DO JSP=1,NSPEC2
                ZSPTBL(ILOCLV,JSP) = ZSPEC(JSP)
              ENDDO
            ENDIF ! LLREADBL
          ENDIF
        ENDIF

        INUM = INUM+1   ! S. HUMI.SPECIFIQUE
        IF (NASPIO(1,INUM).NE.MYPROC) THEN
          IF (IBSET.EQ.MYSETB) THEN
            CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
            DO JSP=1,NSPEC2
              PSPQ(ILOCLV,JSP) = ZSPEC(JSP)
            ENDDO
            IF (LLREADBL) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLREADBL)
              DO JSP=1,NSPEC2
                ZSPQBL(ILOCLV,JSP) = ZSPEC(JSP)
              ENDDO
            ENDIF ! LLREADBL
          ENDIF
        ENDIF

        IF(LNHDYN) THEN
          INUM = INUM+1   ! S. PRESS.DEPARTURE
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                PSPSPD(ILOCLV,JSP) = ZSPEC(JSP)/SITLAF(JLEV)
              ENDDO
              IF (LLREADBL) THEN
                CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLREADBL)
                DO JSP=1,NSPEC2
                  ZSPPDBL(ILOCLV,JSP) = ZSPEC(JSP)/SITLAF(JLEV)
                ENDDO
              ENDIF ! LLREADBL
            ENDIF
          ENDIF

          INUM = INUM+1
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                PSPSVD(ILOCLV,JSP) = ZSPEC(JSP)/SIDPHI(JLEV)
              ENDDO
              IF (LLREADBL) THEN
                CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLREADBL)
                DO JSP=1,NSPEC2
                  ZSPVDBL(ILOCLV,JSP) = ZSPEC(JSP)/SIDPHI(JLEV)
                ENDDO
              ENDIF ! LLREADBL
            ENDIF
          ENDIF

        ENDIF   ! LNHDYN

      ENDDO     ! LOOP JLEV

      IF (.NOT.LELAM) THEN
        DO JVAR=1,NFPASS
          WRITE(UNIT=CLPAS,FMT='(''SCALAIRE.'',I3.3)') JVAR
          DO JLEV=1,NFLEVG
            IBSET=NBSETLEV(JLEV)
            ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
            INUM = INUM+1
            IF (NASPIO(1,INUM).NE.MYPROC) THEN
              IF (IBSET.EQ.MYSETB) THEN
                CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
                DO JSP=1,NSPEC2
                  PSPSV(ILOCLV,JSP,JVAR) = ZSPEC(JSP)
                ENDDO
              ENDIF
            ENDIF
          ENDDO   ! JLEV
        ENDDO     ! JVAR
      ENDIF       ! .NOT. LELAM

      IF(LSPL) THEN   ! S. EAU.LIQUIDE
        DO JLEV=1,NFLEVG
          IBSET=NBSETLEV(JLEV)
          ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
          INUM = INUM+1
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                PSPW(ILOCLV,JSP) = ZSPEC(JSP)
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

      IF (LSPI) THEN   ! S. EAU.SOLIDE
        DO JLEV=1,NFLEVG
          IBSET=NBSETLEV(JLEV)
          ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
          INUM = INUM+1
          IF (NASPIO(1,INUM).NE.MYPROC) THEN
            IF (IBSET.EQ.MYSETB) THEN
              CALL DISSPEC(INUM,1,JLEV,NSPEC2,ZSPEC,LLNOREA)
              DO JSP=1,NSPEC2
                PSPS(ILOCLV,JSP) = ZSPEC(JSP)
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

! END OF PART FOR RECEIVING

!     ------------------------------------------------------------------

      IF (NBSETSP.EQ.MYSETB) THEN
        IF (LLREADBL) THEN
          WRITE(NULOUT,*) ' TEMPERATURE AND HUMIDITY ARE BLENDED'
          CALL EBLEND(NFLSUR,NFLEVL,PSPT,ZSPTBL)
          CALL EBLEND(NFLSUR,NFLEVL,PSPQ,ZSPQBL)
          IF (LNHDYN) THEN
            WRITE(NULOUT,*) 'NONHYD. VARIABLES ARE BLENDED'
            CALL EBLEND(NFLSUR,NFLEVL,PSPSPD,ZSPPDBL)
            CALL EBLEND(NFLSUR,NFLEVL,PSPSVD,ZSPVDBL)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!     The following part has to be computed by the local  proc

      IF (LELAM) THEN

!     3.2 * Passage au vent sur plan projete


        CALL ESPEREEDM(NFLSUR,NFLEVL,ZSPU,ZUVR)
        DO JFLD=1,NFLEVL
          ZUVR(1:NGPTOT,JFLD)=ZUVR(1:NGPTOT,JFLD)
     &         /GM(1:NGPTOT)
        ENDDO
        CALL EREESPEDM(NFLSUR,NFLEVL,ZSPU,ZUVR)
        IF (LLREADBL) THEN
          CALL ESPEREEDM(NFLSUR,NFLEVL,ZSPUBL,ZUVR)
          DO JFLD=1,NFLEVL
            ZUVR(1:NGPTOT,JFLD)=ZUVR(1:NGPTOT,JFLD)
     &         /GM(1:NGPTOT)
          ENDDO
          CALL EREESPEDM(NFLSUR,NFLEVL,ZSPUBL,ZUVR)
        ENDIF

        CALL ESPEREEDM(NFLSUR,NFLEVL,ZSPV,ZUVR)
        DO JFLD=1,NFLEVL
          ZUVR(1:NGPTOT,JFLD)=ZUVR(1:NGPTOT,JFLD)
     &         /GM(1:NGPTOT)
        ENDDO
        CALL EREESPEDM(NFLSUR,NFLEVL,ZSPV,ZUVR)
        IF (LLREADBL) THEN
          CALL ESPEREEDM(NFLSUR,NFLEVL,ZSPVBL,ZUVR)
          DO JFLD=1,NFLEVL
            ZUVR(1:NGPTOT,JFLD)=ZUVR(1:NGPTOT,JFLD)
     &         /GM(1:NGPTOT)
          ENDDO
          CALL EREESPEDM(NFLSUR,NFLEVL,ZSPVBL,ZUVR)
        ENDIF

        WRITE (NULOUT,*) ' ** PASSAGE A up, vp SUSPECADM '

!*    4.1 Transformation of U and V in mean U and mean V and VORT and DIV

        CALL ESPUVVD(CCONF,NFLSUR,NFLEVL,PSPVOR,PSPDIV,ZSPU,ZSPV)
        PSPUB=SPUB
        PSPVB=SPVB

        IF (LLREADBL) THEN
          CALL ESPUVVD(CCONF,NFLSUR,NFLEVL,ZSPVORBL,ZSPDIVBL,
     &     ZSPUBL,ZSPVBL)
          WRITE(NULOUT,*) 'VORT AND DIV ARE BLENDED'
          CALL EBLEND(NFLSUR,NFLEVL,PSPVOR,ZSPVORBL)
          CALL EBLEND(NFLSUR,NFLEVL,PSPDIV,ZSPDIVBL)
        ENDIF

      ENDIF   ! LELAM

!     CHANGE SURFACE PRESSURE VARIABLE TO BE CONSISTANT WITH NLOSP
!      (UNLESS KFILE=3 : FILE CONTAINS DIG. FILTERED GUESS - GUESS)

      IF (NBSETSP.EQ.MYSETB) THEN

        IF ((N3DINI.EQ.0).AND.(KFILE.NE.3)) THEN
          IF (NLOSP.EQ.0) THEN

!           LN(PS)

            IF(Z0SPSP.GT.8.E+4) THEN
              WRITE(NULOUT,*) ' *** SUSPECADM PS ----> LN(PS) ***'
              IF (LELAM) THEN
                CALL ESPEREEDM(1,1,PSPSP,ZREEL)
              ELSE
                CALL SPEREESM(1,1,PSPSP,ZREEL,.FALSE.)
              ENDIF

              DO  JK=1,NGPTOT
                ZREEL(JK)=LOG(ZREEL(JK))
              ENDDO

              IF (LELAM) THEN
                CALL EREESPEDM(1,1,PSPSP,ZREEL)
              ELSE
                CALL REESPESM(1,1,PSPSP,ZREEL)
              ENDIF
            ENDIF

            IF(LLREADBL.AND.Z0SPSPBL.GT.8.E+4) THEN
              WRITE(NULOUT,*) ' *** SUSPECADM PS ----> LN(PS) for guess'
              CALL ESPEREEDM(1,1,ZSPECBL,ZREEL)

              DO  JK=1,NGPTOT
                ZREEL(JK)=LOG(ZREEL(JK))
              ENDDO

              CALL EREESPEDM(1,1,ZSPECBL,ZREEL)
            ENDIF

          ELSEIF(NLOSP.EQ.1) THEN

!           PS

            IF(Z0SPSP.LT.8.E+4) THEN
              WRITE(NULOUT,*) ' *** SUSPECADM LN(PS) ----> PS ***'
              IF (LELAM) THEN
                CALL ESPEREEDM(1,1,PSPSP,ZREEL)
              ELSE
                CALL SPEREESM(1,1,PSPSP,ZREEL,.FALSE.)
              ENDIF

              DO  JK=1,NGPTOT
                ZREEL(JK)=EXP(ZREEL(JK))
              ENDDO

              IF (LELAM) THEN
                CALL EREESPEDM(1,1,PSPSP,ZREEL)
              ELSE
                CALL REESPESM(1,1,PSPSP,ZREEL)
              ENDIF
            ENDIF

            IF(LLREADBL.AND.Z0SPSPBL.LT.8.E+4) THEN
              WRITE(NULOUT,*) ' * SUSPECADM LN(PS) ----> PS for guess'
              CALL ESPEREEDM(1,1,ZSPECBL,ZREEL)

              DO  JK=1,NGPTOT
                ZREEL(JK)=EXP(ZREEL(JK))
              ENDDO

              CALL EREESPEDM(1,1,ZSPECBL,ZREEL)
            ENDIF

          ELSE

            WRITE(NULOUT,*) ' NLOSP ERROR IN SUSPECADM : ',NLOSP
            CALL ABOR1('SUSPECADM: ABOR1 CALLED')

          ENDIF
        ENDIF

        IF (LLREADBL) THEN
          WRITE(NULOUT,*) ' SURFACE PRESSURE IS BLENDED'
          CALL EBLEND(1,1,PSPSP,ZSPECBL)
        ENDIF

      ENDIF   ! NBSETSP.EQ.MYSETB

      IF (LELAM) THEN

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEV
            DO JSE=1,NSPEC2
              PSPSV(JLEV,JSE,JVAR)=0.
            ENDDO
          ENDDO
        ENDDO

      ENDIF


      IF (LSPL) THEN
        CALL LFINFO(IREP,IUNTIN,'S001EAU.LIQUIDE ',
     &              ILENG,IPOSEX)
        IF(.NOT.LRDSPIL.OR.ILENG.LE.0)THEN
          IF(LRDSPIL) WRITE(NULOUT,*) ' THE FILE DOES NOT CONTAIN ',
     &       ' LIQUID WATER : THE FIELD IS SET TO ZERO'
          DO  JLEV=1,NFLEVL
            DO  JNM=1,NSPEC2
              PSPW(JLEV,JNM)=0.0
            ENDDO
          ENDDO
        ENDIF
      ENDIF

      IF (LSPI) THEN
        CALL LFINFO(IREP,IUNTIN,'S001EAU.SOLIDE  ',
     &              ILENG,IPOSEX)
        IF(.NOT.LRDSPIL.OR.ILENG.LE.0)THEN
          IF(LRDSPIL) WRITE(NULOUT,*) ' THE FILE DOES NOT CONTAIN ',
     &       '  SOLID WATER : THE FIELD IS SET TO ZERO'
          DO JLEV=1,NFLEVL
            DO JNM=1,NSPEC2
              PSPS(JLEV,JNM)=0.0
            ENDDO
          ENDDO
        ENDIF
      ENDIF


! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! input

      IF( NPROC.GT.1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' SUSPECADM: ERROR IN MPE_BARRIER')
        ENDIF
      ENDIF

      RETURN

      END SUBROUTINE SUSPECADM
