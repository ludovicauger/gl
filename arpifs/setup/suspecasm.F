      SUBROUTINE SUSPECASM(KFILE,LDFIRST,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,
     &  PSPS,PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,PSPUB,PSPVB,LDINOR)


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NFGISH   ,
     &            NPPPSH   ,NULASE   ,NULASS   ,NBIAS
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NFLEVG   ,NFPASS   ,NFLSUR   ,NMSMAX   ,
     &            NSMAX    ,NSEFRE   ,NSPEC2   ,LSPL     ,LSPI
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,VETAH    ,NSTTYP   ,NHTYP    ,NBDYSZ   ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,VP00
      USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,NSPINDX  ,RLAPDI
      USE YOMCST   , ONLY : RDAY
      USE YOMPHY0  , ONLY : LRDSPIL
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,N3DINI   ,
     &            LRPOLE   ,LNHDYN   ,LELAM    ,LMESSP   ,LBLEND
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGC    , ONLY : GM
      USE YOMOP    , ONLY : CFNISH   ,CFNPL    ,CFNRF    ,CFNGSH   ,
     &            CFNBS    ,CFNFGI   ,CFNANI
      USE YOMDYN   , ONLY : SITLAF   ,SIDPHI   ,NLOSP    ,TSTEP
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU   ,NECHGU   ,NTYPGU
      USE YOMINI   , ONLY : LBIAS
      USE YEMLAP   , ONLY : NESM0
      USE YEMOP    , ONLY : CEFNLSH
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YEMDYN   , ONLY : TEFRCL

#ifdef DOC

!**** *SUSPECASM*  - Initialize the spectral fields from FA.
!           or Initialize the spectral fields of the ALADIN model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model from
!           ARPEGE file or ALADIN files.

!**   Interface.
!     ----------
!        *CALL* *SUSPECASM(.....)*

!        Explicit arguments :
!        --------------------
!        LDFIRST : Logical equal to .TRUE. if initial data
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read
!               KFILE = 5 the CFNPL file is read
!               KFILE = 6 the CFNFGI file is read
!               KFILE = 7 the CFNANI file is read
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

!     Modifications.
!     --------------
!        Original : 93-05-15 (From SUSPEC)
!        D. Giard : 93-08-24 new option KFILE=3
!        R. El Khatib : 95-01-31 new option KFILE=5
!        R. Bubnova:95-01-26 non hydrostatic variables
!        F. Bouttier95-04-25 liquid/solid water fields
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        J.N Thepaut : 96-01-31 new option KFILE=6,7
!        Modified : 95-12-15 J.Boutahar: read the NPPPSH unit file
!                                        in the second part of full-pos
!        Modified 95-12-22 by M.Hamrud    Change of ZREEL layout
!        Modified 96-02-01 A. Horanyi, reorganization of spectral arrays
!                                      for ALADIN
!                 96-12-10 G. Radnoti, spectral blendong for ALADIN 
!                 97-11-04 A. Horanyi ALADIN data assimilation (putting the
!                             modifications of L. Dragulanescu and M. Siroka)
!        Modified 97-12-12 J.N. Thepaut : do not overwrite the frame of the guess
!                                         with the one from FULLPOS files.
!        Modified 98-01-12 P.Le Moigne : test of consistency of the date.
!     ------------------------------------------------------------------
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



      REAL ZREEL(NBDYSZ)
      REAL ZSPEC(NSPEC2), ZSPECTMP(NSPEC2)
      REAL ZSPU(NFLSUR,NSPEC2),ZSPV(NFLSUR,NSPEC2)
      REAL ZUVR(NBDYSZ,NFLEV)
      REAL ZSPUBL(NFLSUR,NSPEC2),ZSPVBL(NFLSUR,NSPEC2)
      REAL ZSPECBL(NSPEC2)      
      REAL ZSPVORBL(NFLSUR,NSPEC2),ZSPDIVBL(NFLSUR,NSPEC2)
      REAL ZSPTBL(NFLSUR,NSPEC2),ZSPQBL(NFLSUR,NSPEC2)
      REAL ZSPPDBL(NFLSUR,NSPEC2),ZSPVDBL(NFLSUR,NSPEC2)
      INTEGER IDATEF(11),IDATEFG(11)
      REAL ZGEMU(NDGSA:NDGEN)
      REAL    Z2SINLA(NDGL)
      CHARACTER*16 CLIDEN,CLLEC,CLBL
      CHARACTER*16 CLPAS
      CHARACTER CLFNISH*19, CLFNISH1*19
      REAL ZPRFO3(0:NFLEVG),ZPRESI(0:NFLEVG),ZRDELP(NFLEVG)
      INTEGER ,ALLOCATABLE ::  ILONG(:)
      INTEGER I2NLOP(NDGL),I2NOZP(NDGL)

      CHARACTER*1 CCONF

#include "fcttim.h"

      INTERFACE
#include "suspecadm.h"
#include "espuvvd.h"
      END INTERFACE

!      -----------------------------------------------------------

      IF (NFPASS.GT.0) ALLOCATE(ILONG(0:NFPASS))

      ZREEL=0.
      ZSPEC=0.
      ZSPU=0.
      ZSPV=0.
      ZUVR=0.


!*       1.    INITIALIZE SPECTRAL FIELDS FROM *FA* FILE.
!              ------------------------------------------

      CCONF='A'

!*       1.1   OPEN FILE.

        CLLEC='CADRE LECTURE   '
        CLBL='CADRE.STANDARD.E'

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
            CALL ABOR1('SUSPECASM: ABOR1 CALLED')
          ENDIF

        ELSE

          IF (LFPART2) THEN
            IUNTIN = NPPPSH
            CLFNISH=CFNPL
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       '         SPECTRAL INITIAL DATA TO BE READ FROM FILE  ',
     &  CLFNISH
          ELSEIF (LDFIRST.AND..NOT.LFPART2) THEN
            IUNTIN = NINISH
            CLFNISH=CFNISH
            IF(KFILE.EQ.1.AND.NCONF.NE.401.AND.NCONF.NE.501) THEN
              IUNTIN = NINMSH
              CLFNISH=CFNGSH
            ELSEIF(KFILE.EQ.2) THEN
              IUNTIN = NFGISH
              CLFNISH=CFNRF
            ENDIF
            IF (LBLEND) THEN
              IUNGIN=NFGISH
              CLFNISH1=CFNRF
            ENDIF
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       '         SPECTRAL INITIAL DATA TO BE READ FROM FILE  ',
     &  CLFNISH
            IF (LBLEND) WRITE(UNIT=NULOUT,FMT='(A)')
     &       '     SPECTRAL GUESS DATA FOR BLENDING TO BE READ FROM 
     &  FILE  ',
     &       CLFNISH1
          ELSEIF (KFILE.EQ.3 .AND. .NOT.LFPART2) THEN
            IUNTIN = NBIAS
            CLFNISH= CFNBS
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       '   BIAS DATA FOR INCREMENTAL DFI TO BE READ FROM FILE  ',
     &  CLFNISH     
          ELSEIF (.NOT.LFPART2) THEN
            IUNTIN = NINISH
            CLFNISH=CEFNLSH
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       '   SPECTRAL LATERAL BOUNDARY DATA TO BE READ FROM FILE  ',
     &  CLFNISH     
          ELSE
            WRITE(*,'('' INVALID ARGUMENT TO SUSPEC, KFILE='',I3)')KFILE
            CALL ABOR1('SUSPECASM: ABOR1 CALLED')
          ENDIF

        ENDIF

        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)

        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF
        IF (LELAM.AND.LBLEND.AND.LDFIRST.AND..NOT.LFPART2) THEN
          LLBLEND=.TRUE. 
          INQUIRE(FILE=CLFNISH1,EXIST=LLEXIST)
          IF (LLEXIST) THEN
            CALL FAITOU(IREP,IUNGIN,.TRUE.,CLFNISH1,'OLD',.TRUE.,
     &       .TRUE.,1,1,INBARI,CLBL)
          ELSE  
            LLBLEND=.FALSE.
            WRITE(UNIT=NULOUT,FMT='(A)')
     &       'BUT NO GUESS FILE FOUND!!!==>BLENDING WONT BE DONE!!'
          ENDIF
        ENDIF                       

        IF (LELAM) THEN

!*       1.2   READ AND TEST SOME FIELD

          ZEPS=1.E-10
          DO J=1,NDGL
            I2NLOP(J)=0.
            I2NOZP(J)=0.
            Z2SINLA(J)=0.
          ENDDO
          CALL CCHIEN(CLLEC,IUNTIN,0)

          ISEFRE=(NMSMAX+1)*(NMSMAX+1)*(NMSMAX+1)*(NMSMAX+1)

        ELSE

!*       1.2   READ AND TEST SOME FIELD

          ZEPS=1.E-10
          CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     &     NDGL,NDLON,NLOEN,NMEN,ZGEMU,NHTYP,NFLEVG,VP00,VALH,VBH,
     &     LRPOLE,NQUAD,0,NDGSA,NDGEN,ZEPS,LLFICP,NULOUT)

          ISEFRE=(NSMAX+1)*(NSMAX+1)

        ENDIF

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
            CALL ABOR1('SUSPECASM: ABOR1 CALLED')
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
            CALL ABOR1('SUSPECASM: ABOR1 CALLED')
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
     &   .NOT.LFPART2.AND.LBLEND.AND.LLBLEND) THEN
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
              CALL ABOR1('SUSPECASM: ABOR1 CALLED')
            ENDIF
            WRITE(UNIT=NULOUT,FMT='(A)')
     &         ' THE GUESS IS AN INITIALIZED ANALYSIS     '
            NECHGU=0
          ELSE
            CALL ABOR1('SUSPECASM: ABOR1 CALLED')
          ENDIF
        ENDIF
        LLREADBL=
     &   LELAM.AND.LDFIRST.AND..NOT.LFPART2.AND.LBLEND.AND.LLBLEND

!*       1.4   READ 2 D FIELDS

        IF(LDINOR) THEN
          CALL FACILE(IREP,IUNTIN,'SPECSURF',1,
     &     'GEOPOTENTIEL',ZSPEC,.TRUE.)
          IF (LELAM) THEN
            DO J=1,NSEFRE
              PSPOR(NSPINDX(J))=ZSPEC(J)
            ENDDO
          ELSE
            CALL SPREORD(1,ZSPEC,PSPOR)
          ENDIF
        ENDIF

        IF (N3DINI.EQ.0) THEN
          CALL FACILE(IREP,IUNTIN,'SURF',1,'PRESSION',ZSPEC,.TRUE.)
          IF (LLREADBL) THEN
            CALL FACILE(IREP,IUNGIN,'SURF',1,'PRESSION',ZSPECBL,.TRUE.)
          ENDIF         
          IF (LELAM) THEN
            DO J=1,NSEFRE
              PSPSP(NSPINDX(J))=ZSPEC(J)
            ENDDO
            IF (LLREADBL) THEN
              DO J=1,NSEFRE
                ZSPEC(NSPINDX(J))=ZSPECBL(J)
              ENDDO
            ENDIF  
          ELSE
            CALL SPREORD(1,ZSPEC,PSPSP)
          ENDIF

!     CHANGE SURFACE PRESSURE VARIABLE TO BE CONSISTANT WITH NLOSP
!      (UNLESS KFILE=3 : FILE CONTAINS DIG. FILTERED GUESS - GUESS)

          IF (LELAM) THEN
            KVAL=NESM0(0)
          ELSE
            KVAL=NASM0(0)
          ENDIF

          IF (KFILE.NE.3) THEN
            IF (NLOSP.EQ.0) THEN

!           LN(PS)

              IF(PSPSP(KVAL).GT.8.E+4) THEN
                WRITE(NULOUT,*) ' ****** SUSPEC PS ----> LN(PS) ***'
                IF (LELAM) THEN
                  CALL ESPEREESM(1,1,PSPSP,ZREEL)
                ELSE
                  CALL SPEREESM(1,1,PSPSP,ZREEL,.FALSE.)
                ENDIF
                DO JGL=1,NDGL
                  DO JLON=1,NLOEN(JGL)
                    ZREEL(JLON+NSTAGP(JGL)) = LOG(ZREEL(JLON+
     &               NSTAGP(JGL)))
                  ENDDO
                ENDDO
                IF (LELAM) THEN
                  CALL EREESPESM(1,1,PSPSP,ZREEL)
                ELSE
                  CALL REESPESM(1,1,PSPSP,ZREEL)
                ENDIF
              ENDIF
              IF (LLREADBL.AND.ZSPEC(KVAL).GT.8.E+4) THEN
                WRITE(NULOUT,*) ' ****** SUSPEC PS ----> LN(PS) for 
     &           guess'              
                CALL ESPEREESM(1,1,ZSPEC,ZREEL)     
                DO JGL=1,NDGL
                  DO JLON=1,NLOEN(JGL)
                    ZREEL(JLON+NSTAGP(JGL)) = LOG(ZREEL(JLON+
     &               NSTAGP(JGL))) 
                  ENDDO
                ENDDO
                CALL EREESPESM(1,1,ZSPEC,ZREEL) 
              ENDIF                              
            ELSEIF(NLOSP.EQ.1) THEN

!           PS

              IF(PSPSP(KVAL).LT.8.E+4) THEN
                WRITE(NULOUT,*) ' ****** SUSPEC LN(PS) ----> PS ***'
                IF (LELAM) THEN
                  CALL ESPEREESM(1,1,PSPSP,ZREEL)
                ELSE
                  CALL SPEREESM(1,1,PSPSP,ZREEL,.FALSE.)
                ENDIF
                DO JGL=1,NDGL
                  DO JLON=1,NLOEN(JGL)
                    ZREEL(JLON+NSTAGP(JGL)) = EXP(ZREEL(JLON+
     &               NSTAGP(JGL)))
                  ENDDO
                ENDDO
                IF (LELAM) THEN
                  CALL EREESPESM(1,1,PSPSP,ZREEL)
                ELSE
                  CALL REESPESM(1,1,PSPSP,ZREEL)
                ENDIF
              ENDIF
              IF(LLREADBL.AND.ZSPEC(KVAL).LT.8.E+4) THEN            
                WRITE(NULOUT,*) ' **** SUSPEC LN(PS) ----> PS for guess'
                CALL ESPEREESM(1,1,ZSPEC,ZREEL)
                DO JGL=1,NDGL
                  DO JLON=1,NLOEN(JGL)
                    ZREEL(JLON+NSTAGP(JGL)) = EXP(ZREEL(JLON+
     &               NSTAGP(JGL)))
                  ENDDO
                ENDDO
                CALL EREESPESM(1,1,ZSPEC,ZREEL)
              ENDIF    
            ELSE
              WRITE(NULOUT,*) ' NLOSP ERROR IN SUSPEC : ',NLOSP
              CALL ABOR1('SUSPECASM: ABOR1 CALLED')
            ENDIF
          ENDIF
          IF (LLREADBL) THEN
            WRITE(NULOUT,*) ' SURFACE PRESSURE IS BLENDED'
            CALL EBLEND(1,1,PSPSP,ZSPEC)
          ENDIF        

!*       1.5   READ 3 D FIELDS

          DO JLEV=1,NFLEVG

            IF (LELAM) THEN

              CALL FACILE(IREP,IUNTIN,'S',JLEV,'WIND.U.PHYS',
     &         ZSPEC,.TRUE.)
              DO JSE=1,NSEFRE
                ZSPU(JLEV,NSPINDX(JSE)) = ZSPEC(JSE)
              ENDDO
              IF (LLREADBL) THEN
                CALL FACILE(IREP,IUNGIN,'S',JLEV,'WIND.U.PHYS',
     &           ZSPECBL,.TRUE.)
                DO JSE=1,NSEFRE
                  ZSPUBL(JLEV,NSPINDX(JSE)) = ZSPECBL(JSE)
                ENDDO
              ENDIF         

              CALL FACILE(IREP,IUNTIN,'S',JLEV,'WIND.V.PHYS',
     &         ZSPEC,.TRUE.)
              DO JSE=1,NSEFRE
                ZSPV(JLEV,NSPINDX(JSE)) = ZSPEC(JSE)
              ENDDO
              IF (LLREADBL) THEN
                CALL FACILE(IREP,IUNGIN,'S',JLEV,'WIND.V.PHYS',
     &           ZSPECBL,.TRUE.)
                DO JSE=1,NSEFRE
                  ZSPVBL(JLEV,NSPINDX(JSE)) = ZSPECBL(JSE) 
                ENDDO
              ENDIF 

            ELSE

              CALL FACILE(IREP,IUNTIN,'S',JLEV,'FONC.COURANT',ZSPEC,
     &         .TRUE.)
              CALL SPREORD(1,ZSPEC,ZSPECTMP)
              DO JSP=1,NSPEC2
                PSPVOR(JLEV,JSP) = ZSPECTMP(JSP)*RLAPDI(NVALUE(JSP))
              ENDDO

              CALL FACILE(IREP,IUNTIN,'S',JLEV,'POT.VITESSE',
     &         ZSPEC,.TRUE.)
              CALL SPREORD(1,ZSPEC,ZSPECTMP)
              DO JSP=1,NSPEC2
                PSPDIV(JLEV,JSP) = ZSPECTMP(JSP)*RLAPDI(NVALUE(JSP))
              ENDDO

            ENDIF

            CALL FACILE(IREP,IUNTIN,'S',JLEV,'TEMPERATURE',ZSPEC,.TRUE.)
            DO JSE=1,MIN(NSEFRE,ISEFRE)
              PSPT(JLEV,NSPINDX(JSE)) = ZSPEC(JSE)
            ENDDO
            IF (LLREADBL) THEN
              CALL FACILE(IREP,IUNGIN,'S',JLEV,'TEMPERATURE',
     &         ZSPECBL,.TRUE.)
              DO JSE=1,MIN(NSEFRE,ISEFRE)
                ZSPTBL(JLEV,NSPINDX(JSE)) = ZSPECBL(JSE)
              ENDDO
            ENDIF                   

            CALL FACILE(IREP,IUNTIN,'S',JLEV,'HUMI.SPECIFIQUE',ZSPEC,
     &       .TRUE.)
            DO JSE=1,MIN(NSEFRE,ISEFRE)
              PSPQ(JLEV,NSPINDX(JSE)) = ZSPEC(JSE)
            ENDDO
            IF (LLREADBL) THEN
              CALL FACILE(IREP,IUNGIN,'S',JLEV,'HUMI.SPECIFIQUE',
     &         ZSPECBL,
     &         .TRUE.)          
              DO JSE=1,MIN(NSEFRE,ISEFRE)
                ZSPQBL(JLEV,NSPINDX(JSE)) = ZSPECBL(JSE)
              ENDDO
            ENDIF 

            IF(LNHDYN) THEN
              CALL FACILE(IREP,IUNTIN,'S',JLEV,'PRESS.DEPARTURE',ZSPEC,
     &         .TRUE.)
              DO JSE=1,MIN(NSEFRE,ISEFRE)
                PSPSPD(JLEV,NSPINDX(JSE)) = ZSPEC(JSE)/SITLAF(JLEV)
              ENDDO
              IF (LLREADBL) THEN
                CALL FACILE(IREP,IUNGIN,'S',JLEV,'PRESS.DEPARTURE',
     &           ZSPECBL,.TRUE.)
                DO JSE=1,MIN(NSEFRE,ISEFRE)
                  ZSPPDBL(JLEV,NSPINDX(JSE)) = ZSPECBL(JSE)/
     &             SITLAF(JLEV) 
                ENDDO
              ENDIF

              CALL FACILE(IREP,IUNTIN,'S',JLEV,'VERTIC.DIVERGENC',ZSPEC,
     &         .TRUE.)
              DO JSE=1,MIN(NSEFRE,ISEFRE)
                PSPSVD(JLEV,NSPINDX(JSE)) = ZSPEC(JSE)/SIDPHI(JLEV)
              ENDDO
              IF (LLREADBL) THEN
                CALL FACILE(IREP,IUNGIN,'S',JLEV,'VERTIC.DIVERGENC',
     &           ZSPECBL,.TRUE.)
                DO JSE=1,MIN(NSEFRE,ISEFRE)
                  ZSPVDBL(JLEV,NSPINDX(JSE)) = ZSPECBL(JSE)/SIDPHI(JLEV)
                ENDDO
              ENDIF                
            ENDIF

          ENDDO
          IF (LLREADBL) THEN
            DO JLEV=1,NFLEVG
              WRITE(NULOUT,*) ' TEMPERATURE AND HUMIDITY ARE BLENDED'
              CALL EBLEND(NFLSUR,NFLEVG,PSPT,ZSPTBL)
              CALL EBLEND(NFLSUR,NFLEVG,PSPQ,ZSPQBL)
              IF (LNHDYN) THEN
                WRITE(NULOUT,*) 'NONHYD. VARIABLES ARE BLENDED'
                CALL EBLEND(NFLSUR,NFLEVG,PSPSPD,ZSPPDBL)
                CALL EBLEND(NFLSUR,NFLEVG,PSPSVD,ZSPVDBL)
              ENDIF   
            ENDDO
          ENDIF                     

          IF (LELAM) THEN

!     3.2 * Passage au vent sur plan projete

            CALL ESPEREESM(NFLSUR,NFLEV,ZSPU,ZUVR)
            DO JGL = 1, NDGL
              DO JLON = 1, NLOEN(JGL)
                DO JLEV = 1, NFLEV
                  ZUVR(JLON+NSTAGP(JGL),JLEV)=ZUVR(JLON+NSTAGP(JGL),
     &             JLEV)
     &             /GM(JLON+NSTAGP(JGL))
                ENDDO
              ENDDO
            ENDDO
            CALL EREESPESM(NFLSUR,NFLEV,ZSPU,ZUVR)
            IF (LLREADBL) THEN
              CALL ESPEREESM(NFLSUR,NFLEV,ZSPUBL,ZUVR)
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  DO JLEV=1,NFLEV
                    ZUVR(JLON+NSTAGP(JGL),JLEV)=ZUVR(JLON+NSTAGP(JGL),
     &               JLEV)
     &               /GM(JLON+NSTAGP(JGL))
                  ENDDO
                ENDDO
              ENDDO
              CALL EREESPESM(NFLSUR,NFLEV,ZSPUBL,ZUVR)    
            ENDIF  

            CALL ESPEREESM(NFLSUR,NFLEV,ZSPV,ZUVR)
            DO JGL = 1, NDGL
              DO JLON = 1, NLOEN(JGL)
                DO JLEV = 1, NFLEV
                  ZUVR(JLON+NSTAGP(JGL),JLEV)=ZUVR(JLON+NSTAGP(JGL),
     &             JLEV)
     &             /GM(JLON+NSTAGP(JGL))
                ENDDO
              ENDDO
            ENDDO
            CALL EREESPESM(NFLSUR,NFLEV,ZSPV,ZUVR)
            IF (LLREADBL) THEN
              DO JGL = 1, NDGL
                DO JLON = 1, NLOEN(JGL)
                  DO JLEV = 1, NFLEV
                    ZUVR(JLON+NSTAGP(JGL),JLEV)=ZUVR(JLON+NSTAGP(JGL),
     &               JLEV)
     &               /GM(JLON+NSTAGP(JGL))
                  ENDDO
                ENDDO
              ENDDO
              CALL EREESPESM(NFLSUR,NFLEV,ZSPVBL,ZUVR)     
            ENDIF


            WRITE (NULOUT,*) ' ** PASSAGE A up, vp SUESPEC '

!*    4.1 Transformation of U and V in mean U and mean V and VORT and DIV

            CALL ESPUVVD(CCONF,NFLSUR,NFLEV,PSPVOR,PSPDIV,ZSPU,ZSPV)

            PSPUB=SPUB
            PSPVB=SPVB
            IF (LLREADBL) THEN
              CALL ESPUVVD(CCONF,NFLSUR,NFLEV,ZSPVORBL,
     &         ZSPDIVBL,ZSPUBL,ZSPVBL)
              WRITE(NULOUT,*) 'VORT AND DIV ARE BLENDED'
              CALL EBLEND(NFLSUR,NFLEV,PSPVOR,ZSPVORBL)
              CALL EBLEND(NFLSUR,NFLEV,PSPDIV,ZSPDIVBL)
            ENDIF 

!*          ADDITIONAL INITIALIZATION OF TRACERS

            DO JVAR=1,NFPASS
              DO JLEV=1,NFLEV
                DO JSE=1,NSEFRE
                  PSPSV(JLEV,JSE,JVAR)=0.
                ENDDO
              ENDDO
            ENDDO

          ELSE

!*        1.6   ADDITIONAL INITIALIZATION OF TRACERS

            DO JVAR=1,NFPASS
              WRITE(UNIT=CLPAS,FMT='(''S001SCALAIRE.'',I3.3)') JVAR
              CALL LFINFO(IREP,IUNTIN,CLPAS,ILONG(JVAR),IPOSEX)
              IF (ILONG(JVAR).EQ.0) THEN
                WRITE(NULOUT,*) ' THE FILE DOES NOT CONTAIN ',CLPAS
                WRITE(NULOUT,*) ' IT IS THUS INITIALIZED BY A PROFILE '
     &           ,' CLIM O3 M ON THE FIRST SPECTRAL COEF.   '
                ZPRESI(0)=VP00*VETAH(0)
                DO JLEV=1,NFLEVG
                  ZPRESI(JLEV)=VP00*VETAH(JLEV)
                  ZRDELP(JLEV)=1./VP00/(VETAH(JLEV)-VETAH(JLEV-1))
                ENDDO
                CALL SUOZON (1,1,1,NFLEVG,ZPRFO3,.FALSE.,ZPRESI,ZRDELP)
              ENDIF
            ENDDO
            DO JVAR=1,NFPASS
              WRITE(UNIT=CLPAS,FMT='(''SCALAIRE.'',I3.3)') JVAR
              DO JLEV=1,NFLEVG
                IF (ILONG(JVAR).NE.0) THEN
                  CALL FACILE(IREP,IUNTIN,'S',JLEV,CLPAS,ZSPEC,.TRUE.)
                  DO JSE=1,MIN(NSEFRE,ISEFRE)
                    PSPSV(JLEV,NSPINDX(JSE),JVAR) = ZSPEC(JSE)
                  ENDDO
                ELSE
                  PSPSV(JLEV,1,JVAR) = ZPRFO3(JLEV)
                  DO JSE=2,MIN(NSEFRE,ISEFRE)
                    PSPSV(JLEV,NSPINDX(JSE),JVAR) = 0.
                  ENDDO
                ENDIF
              ENDDO
            ENDDO

          ENDIF

        ENDIF

!*       1.7   LIQUID WATER
        IF (LSPL) THEN
          CALL LFINFO(IREP,IUNTIN,'S001EAU.LIQUIDE ',
     &     ILENG,IPOSEX)
          IF(LRDSPIL.AND.ILENG.GT.0)THEN
            DO JLEV=1,NFLEVG
              CALL FACILE(IREP,IUNTIN,'S',JLEV,'EAU.LIQUIDE    ',ZSPEC,
     &         .TRUE.)
              DO JSE=1,MIN(NSEFRE,ISEFRE)
                PSPW(JLEV,JSE) = ZSPEC(JSE)
              ENDDO
            ENDDO
          ELSE
            IF(LRDSPIL) WRITE(NULOUT,*) ' THE FILE DOES NOT CONTAIN ',
     &       ' LIQUID WATER : THE FIELD IS SET TO ZERO'
            DO JLEV=1,NFLEVG
              DO JNM=1,NSPEC2
                PSPW(JLEV,JNM)=0.0
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*       1.8   ICE
        IF (LSPI) THEN
          CALL LFINFO(IREP,IUNTIN,'S001EAU.SOLIDE  ',
     &     ILENG,IPOSEX)
          IF(LRDSPIL.AND.ILENG.GT.0)THEN
            DO JLEV=1,NFLEVG
              CALL FACILE(IREP,IUNTIN,'S',JLEV,'EAU.SOLIDE     ',ZSPEC,
     &         .TRUE.)
              DO JSE=1,MIN(NSEFRE,ISEFRE)
                PSPS(JLEV,JSE) = ZSPEC(JSE)
              ENDDO
            ENDDO
          ELSE
            IF(LRDSPIL) WRITE(NULOUT,*) ' THE FILE DOES NOT CONTAIN ',
     &       '  SOLID WATER : THE FIELD IS SET TO ZERO'
            DO JLEV=1,NFLEVG
              DO JNM=1,NSPEC2
                PSPS(JLEV,JNM)=0.0
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*       1.9   CLOSE FILE
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPECASM
