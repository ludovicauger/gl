      SUBROUTINE EVCOST(PZF)

!**** *EVCOST*  - SYNTHESIS OF THE COST FUNCTION

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *EVCOST(PZF)

!        Explicit arguments :
!        --------------------
!        PZF - value of the cost function

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        PRTJO

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified by D. Vasiljevic: 90-11-19
!        Modified by F. Rabier and J.N Thepaut: 91-01-15
!        Modified by E. Andersson: 91-10-08
!        Modified by L.Labbe: 93-03-10 (Add Jb term for NCONF=821)
!        E. Andersson: 94-03-28 Make Jo accumulation reproducible
!        M. Hamrud   : 95-10-09 New CMA format 
!        L. Isaksen  : 96-05-05 Adapted for Message Passing
!        F. Bouttier : 96-05-30 Improve GREPCOST printout
!        R. El Khatib: 97-12-05 LFI portability
!        L. Dragulanescu : 97 MAY 3DVAR ALADIN
!        E.Andersson   98-08-18 TOVS control variable
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NF3D     ,NFD2D    ,NFC2D    ,
     &            NSMAX
      USE YOMDIMO  , ONLY : NOBTOTG  ,NACTIM   ,NMXSOBT  ,NMXAREA
      USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
      USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LOBS     ,LOBSC1   ,
     &            LOBSIO   ,LSIMOB   ,LMESSP   ,NPRINTLEV,LELAM
      USE YOMCOSJC , ONLY : FJCCOST  ,RINCLJC
      USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
      USE YOMCOSJO1, ONLY : FJO      ,FJOS
      USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
      USE YEMCOSJR , ONLY : FUVB
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,
     &            NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,NTSLSCAOFF,
     &            NTSLOTNO
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL   ,NFFUNC   ,NFSPNC   ,
     &            NULUSR4  ,NULERR
      USE YOMCUN   , ONLY : CMAFILES
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL  ,NITER4D  ,
     &            LZOWA    ,LNORT0   ,LJC      ,LWRIFI
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMGLOBS , ONLY : NUSEQIND
      USE YOMOP    , ONLY : CFNFUN   ,CFNSNC
      USE YOMTNEWT , ONLY : LSIMPLE
      USE YOMCVA   , ONLY : NVATOVV

      IMPLICIT LOGICAL(L)

      REAL, INTENT(OUT) :: PZF
      CHARACTER*16 CLSPNC,CLFUNC*16,CLAR1*5
      REAL ZSPALTG(NFLEVG,NF3D,0:NSMAX)
      REAL ZSPSURG(NFD2D,0:NSMAX)
      REAL,ALLOCATABLE :: ZFBCOSTG(:,:)
      REAL,ALLOCATABLE :: ZFCCOSTG(:,:)
      REAL ZFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)
      REAL ZFJOS(NOBTOTG)

      INTERFACE
#include "gathercost1.h"
#include "gathercost2.h"
#include "gathercosto.h"
      END INTERFACE
!     ------------------------------------------------------------------

!*       1.       SYNTHESIS
!                 ---------

      ALLOCATE (ZFBCOSTG(SIZE(FJBCOST,1),0:NSMAX))
      ALLOCATE (ZFCCOSTG(SIZE(FJCCOST,1),0:NSMAX))
      IREP=0
      PZF=0.
      IF(LOBSC1) THEN
        LJC=.FALSE.
        LGUESS=.FALSE.
        LSIMOB=.FALSE.
      ENDIF
      LLPRINT=NPRINTLEV.GE.1

!*          1.1   GATHER CONTRIBUTIONS TO COST FUNCTIONS FROM OTHER PE'S

      IF (MOD(NCONF,100)/10.EQ.2) THEN
        ZFBCOSTG(:,:)=0.
        ZFCCOSTG(:,:)=0.
      ELSEIF (LJC.OR.
     &    (.NOT.LSIMOB.AND..NOT.LOBSC1).OR.(LSIMOB.AND.LGUESS)) THEN
        CALL GATHERCOST1(SIZE(FJBCOST,1)
     &                  ,FJBCOST,FJCCOST,ZFBCOSTG,ZFCCOSTG)
      ELSE
        ZFBCOSTG(:,:)=HUGE(Z)
        ZFCCOSTG(:,:)=HUGE(Z)
      ENDIF
      IF(LOBS.AND..NOT.LSIMOB) THEN
        CALL GATHERCOSTO(FJO,FJOS,ZFJO,ZFJOS)
      ELSEIF(.NOT.LSIMOB) THEN
        ZFJO(:,:,:,:,:) = 0.0
        ZFJOS(:) = 0.0
      ENDIF

!*          1.2   JC

      ZZFJCT=0.0
      IF (LJC) THEN
        ZZF=PZF
        DO JVAR=1,NF3D
          DO JM=0,NSMAX
            PZF=PZF+ZFCCOSTG(JVAR,JM)*RINCLJC(JVAR)
          ENDDO
        ENDDO
        ZZFJCA=PZF-ZZF

        ZZF=PZF
        DO JVAR=1,NFD2D
          DO JM=0,NSMAX
            PZF=PZF+ZFCCOSTG(NF3D+JVAR,JM)*RINCLJC(NF3D+JVAR)
          ENDDO
        ENDDO
        ZZFJCS=PZF-ZZF
        ZZFJCT=ZZFJCA+ZZFJCS

        IF(LLPRINT) THEN
          WRITE(UNIT=NULOUT,FMT='(1X,''CONSTR. FUNC. JC:''
     &        ,E12.6,'' (ALT) '',E12.6,'' (SURF)   ++''
     &        ,'' NSIM4D= '',I4,'' ++'')') ZZFJCA,ZZFJCS,NSIM4D
          DO JVAR=1,NF3D+NFD2D
            ZFCC=0.
            DO JM=0,NSMAX
              ZFCC=ZFCC+ZFCCOSTG(JVAR,JM)*RINCLJC(JVAR)
!             WRITE(UNIT=NULOUT,FMT='(1X,''JVAR = '',I3,1X,''JM = '',
!    S             I3,1X,E12.6)')JVAR,JM,ZFCCOSTG(JVAR,JM)*RINCLJC(JVAR)
!    S             ZFCC
            ENDDO
            WRITE(UNIT=NULOUT,FMT='(1X,''JVAR = '',I3,1X,E12.6)')JVAR,
     &           ZFCC
          ENDDO
        ENDIF
      ENDIF

!*          1.3   JB

      ZZFJGT=0.0
      IF((.NOT.LSIMOB.AND..NOT.LOBSC1).OR.(LSIMOB.AND.LGUESS)) THEN
        ZZF=PZF
        DO JVAR=1,NF3D
          DO JM=0,NSMAX
            PZF=PZF+ZFBCOSTG(JVAR,JM)*RINCLJB(JVAR)
          ENDDO
        ENDDO
        ZZFJGA=PZF-ZZF

        IF(LOROCTV)THEN
          IF2D=NFD2D+NFC2D
        ELSE
          IF2D=NFD2D
        ENDIF
        ZZF=PZF
        DO JVAR=1,IF2D
          IVAR=NF3D+JVAR
          DO JM=0,NSMAX
            PZF=PZF+ZFBCOSTG(IVAR,JM)*RINCLJB(IVAR)
          ENDDO
        ENDDO
        ZZFJGS=PZF-ZZF

        ZZF=PZF
        DO JVAR=1,NVATOVV
          IVAR=NF3D+IF2D+JVAR
          DO JM=0,NSMAX
            PZF=PZF+ZFBCOSTG(IVAR,JM)*RINCLJB(IVAR)
          ENDDO
        ENDDO
        ZZFJGTOV=PZF-ZZF

        ZZFJGT=ZZFJGA+ZZFJGS+ZZFJGTOV

        WRITE(UNIT=NULOUT,FMT='(1X,''DIST. FUNC. JB:''
     &       ,E12.6,'' (ALT) '',E12.6,'' (SURFACE) ''
     &       ,E12.6,'' (TOVS) '','' NSIM4D= '',I4,'' ++'')')
     &      ZZFJGA,ZZFJGS,ZZFJGTOV,NSIM4D
        IF(LLPRINT) THEN
          DO JVAR=1,SIZE(ZFBCOSTG,1)
            ZFCC=0.
            DO JM=0,NSMAX
              ZFCC=ZFCC+ZFBCOSTG(JVAR,JM)*RINCLJB(JVAR)
!             WRITE(UNIT=NULOUT,FMT='(1X,''JVAR = '',I3,1X,''JM = '',
!    S             I3,1X,E12.6)')JVAR,JM,ZFBCOSTG(JVAR,JM)*RINCLJB(JVAR)
            ENDDO
            WRITE(UNIT=NULOUT,FMT='(1X,''JVAR = '',I3,1X,E12.6)')JVAR,
     &            ZFCC
          ENDDO
        ENDIF
      ENDIF

!*          1.4   JO

      IF(.NOT.LSIMOB)                THEN

!        SUM DIAGNOSTIC JO TABLE
        ZSUM=0.
        DO JOTP=1,NMXOTP
          DO JSTP=1,NMXSOBT
            DO JVAR=1,NMXVAR
              DO JARE=1,NMXAREA
                ZSUM=ZSUM+ZFJO(1,JOTP,JSTP,JVAR,JARE)
              ENDDO
            ENDDO
          ENDDO
        ENDDO

!        SUM ACTUAL JO TABLE


        ZZFJO=0.0
        DO J=1,NOBTOTG
          IF(LMESSP) THEN
            ZZFJO=ZZFJO+ZFJOS(NUSEQIND(J))
          ELSE
            ZZFJO=ZZFJO+ZFJOS(J)
          ENDIF
        ENDDO
        PZF=PZF+ZZFJO

        ZDIF = 1.E-8
        IF(ABS(ZSUM-ZZFJO)/MAX(1.0,ZZFJO).GT.ZDIF) THEN
          WRITE(NULERR,*) ' TWO ESTIMATES OF JO: ',ZSUM,ZZFJO
          WRITE(NULERR,*) ' THE DIAGNOSTIC JO TABLE',
     &          ' AND THE ACTUAL JO ACCUMULATION DO NOT AGREE'
          CALL ABOR1('EVCOST: DIAGNOSTIC JO TABLE AND ACTUAL '//
     &     'JO ACCUMULATION DO NOT AGREE')
        ENDIF
        WRITE(UNIT=NULOUT,FMT='(1X,''OBS DISTANCE FUNCTION JO=''
     &       ,E22.16,'' NSIM4D= '',I4,'' =='')') ZZFJO,NSIM4D

!             Summarize all cost functions

        WRITE(NULOUT,'('' GREPCOST - LSIMPLE,ITER,SIM,JO,JB,JC '',
     &     L1,2(1X,I3),3(1X,E22.16))')
     &       LSIMPLE,NITER4D,NSIM4D,ZZFJO,ZZFJGT,ZZFJCT
        IF(NITER4D.LE.5) THEN
          WRITE(NULOUT,'('' GREPCOST_hex - LSIMPLE,ITER,SIM,JO,JB,JC '',
     &       L1,2(1X,I3),3(1X,Z17))')
     &         LSIMPLE,NITER4D,NSIM4D,ZZFJO,ZZFJGT,ZZFJCT
        ENDIF

        IF (NDIAG.NE.0.AND.(NSIM4D.EQ.0.OR.NSIM4D.EQ.NSIM4DL)) THEN
          CALL PRTJO(NULOUT,ZFJO)
        ENDIF

      ENDIF

!*          1.5   JR

      IF (LSIMOB) THEN

!  --- WRITE THE COST FUNCTION BY WAVE NUMBER  ------------------
!  --- AND PRINT IT IF (LNORT0)                ------------------
!  --- AND WRITE ON FILE  IF (LNORT0)          ------------------
!  --- NO PRINTS ARE DONE IN GRTEST            ------------------


        IF (NDIAG.NE.0) THEN
          CALL GATHERCOST2(FSPALT,FSPSUR,ZSPALTG,ZSPSURG)
          IF (LNORT0) THEN
            IF (LZOWA) THEN
              WRITE(UNIT=NULOUT,
     &         FMT='(1X,''= COST FUNCTION DISTANCE BY ZONAL W.N. ='')')
            ELSE
              WRITE(UNIT=NULOUT,
     &         FMT='(1X,''= COST FUNCTION DISTANCE BY TOTAL W.N. ='')')
            ENDIF
            DO JM=0,NSMAX
              WRITE(UNIT=NULOUT,FMT='(1X,''WAVE NUMBER = '',I3)') JM
              ZZF=0.
              DO JVAR=1,NF3D-1
                DO JLEV=1,NFLEVG
                  ZZF=ZZF+ZSPALTG(JLEV,JVAR,JM)
                ENDDO
                WRITE(UNIT=NULOUT,FMT='(1X,''ALT JVAR = '',I3)') JVAR
                WRITE(UNIT=NULOUT,FMT='(1X,10(1X,E12.6))')
     &           (ZSPALTG(JLEV,JVAR,JM),JLEV=1,NFLEVG)
              ENDDO  
              DO JVAR=1,NFD2D
                ZZF=ZZF+ZSPSURG(JVAR,JM)
                WRITE(UNIT=NULOUT,FMT='(1X,''SUR JVAR = '',I3,1X,E12.6)'
     &           ) JVAR, ZSPSURG(JVAR,JM)
              ENDDO
              IF (LZOWA) THEN
                WRITE(NULOUT,'(1X,''TOTAL NORM  (FOR JM = '',I3,
     &            '')  = '',E12.6)') JM,ZZF
              ELSE
                WRITE(NULOUT,'(1X,''TOTAL NORM  (FOR JN = '',I3,
     &            '')  = '',E12.6)') JM,ZZF
              ENDIF
            ENDDO  

          ELSEIF(LWRIFI) THEN
            ILONGA=NFLEVG*NF3D*(NSMAX+1)
            ILONGS=NFD2D*(NSMAX+1)
            CLAR1=CFNSNC(1:5)
            WRITE(CLSPNC,'(A5,A5,I4.4)') CLAR1,'SIMUL',NSIM4D
            WRITE(UNIT=NULOUT,
     &          FMT='('' COST FUNCTION WRITTEN  (BY   W.N.) '',
     &          ''ON FILE '',A16,2X,'' AT SIMUL = '',I4)') CLSPNC,NSIM4D
            CALL LFIINTECR(IREP,NFSPNC,CLSPNC,NSIM4D,1)
            WRITE(CLSPNC,'(A5,A5,I4.4)') CLAR1,'ALTIT',NSIM4D
            WRITE(UNIT=NULOUT,
     &          FMT='('' COST FUNCTION WRITTEN  (BY   W.N.) '',
     &          ''ON FILE '',A16,2X,'' AT SIMUL = '',I4)') CLSPNC,NSIM4D
            CALL LFIECR(IREP,NFSPNC,CLSPNC,ZSPALTG,ILONGA)
            WRITE(CLSPNC,'(A5,A5,I4.4)') CLAR1,'SURFA',NSIM4D
            WRITE(UNIT=NULOUT,
     &          FMT='('' COST FUNCTION WRITTEN  (BY   W.N.) '',
     &          ''ON FILE '',A16,2X,'' AT SIMUL = '',I4)') CLSPNC,NSIM4D
            CALL LFIECR(IREP,NFSPNC,CLSPNC,ZSPSURG,ILONGS)
          ENDIF
        ENDIF

! ------   TOTAL DISTANCE FUNCTION --------------------------------

        DO JVAR=1,NF3D
          DO JLEV=1,NFLEVG
            DO JM=0,NSMAX
              PZF=PZF+ZSPALTG(JLEV,JVAR,JM)*FALTSEL(JLEV,JVAR)
            ENDDO  
          ENDDO  
        ENDDO  
        DO JVAR=1,NFD2D
          DO JM=0,NSMAX
            PZF=PZF+ZSPSURG(JVAR,JM)*FSURSEL(JVAR)
          ENDDO  
        ENDDO  
        IF (LELAM) THEN
           DO JVAR=1,2
             DO JLEV=1,NFLEVG
               PZF=PZF+FUVB(1,JLEV,JVAR)+FUVB(2,JLEV,JVAR)
             ENDDO
           ENDDO
        ENDIF

        IF(NDIAG.NE.0) THEN
          IF (LNORT0) THEN
            WRITE(NULOUT,
     &          FMT='(1X,''DIST AT T = 0(SIMUL. = '',I3,1X,
     &          '') = '',E12.6)') NSIM4D,PZF
            WRITE(NULOUT,FMT='(1X,''== DISTANCE FUNCTION JT0=='')')
          ELSE
            WRITE(NULOUT,FMT='(1X,''COST FUNCTION (SIMUL. = '',I3,1X,
     &          '') = '',E12.6)') NSIM4D,PZF
            WRITE(NULOUT,FMT='(1X,''== DISTANCE FUNCTION JR=='')')
          ENDIF
          DO  JVAR=1,NF3D
            ZZCOST=0.
            DO JM=0,NSMAX
              DO JLEV=1,NFLEVG
                ZZCOST=ZZCOST+ZSPALTG(JLEV,JVAR,JM)*FALTSEL(JLEV,JVAR)
              ENDDO  
            ENDDO  
            WRITE(UNIT=NULOUT,FMT='(1X,''ALT JVAR = '',I3,'' COST = '',
     &      E12.6)') JVAR,ZZCOST
          ENDDO  
          DO  JVAR=1,NFD2D
            ZZCOST=0.
            DO JM=0,NSMAX
              ZZCOST=ZZCOST+ZSPSURG(JVAR,JM)*FSURSEL(JVAR)
            ENDDO  
            WRITE(UNIT=NULOUT,FMT='(1X,''SUR JVAR = '',I3,'' COST = '',
     &      E12.6)') JVAR,ZZCOST
          ENDDO  
          IF (LELAM) THEN
            DO JVAR=1,2
              WRITE(UNIT=NULOUT,FMT='(1X,''JVAR = '',I3,I3)') JVAR
              WRITE(UNIT=NULOUT,FMT='(1X,E12.6)') 
     &          (FUVB(1,JLEV,JVAR), JLEV=1,NFLEVG) 
            ENDDO
          ENDIF

          IF(LWRIFI.AND..NOT.LNORT0) THEN
            CLAR1=CFNFUN(1:5)
            WRITE(CLFUNC,'(A5,A5,I4.4)') CLAR1,'SIMUL',NSIM4D
            WRITE(NULOUT,FMT='(1X,'' TOTAL DIST. FUNCTION ON FILE '',
     &          A16,2X,'' AT SIMUL = '',I4)') CLFUNC,NSIM4D
            CALL LFIINTECR(IREP,NFFUNC,CLFUNC,NSIM4D,1)
            WRITE(CLFUNC,'(A5,A5,I4.4)') CLAR1,'FUNCT',NSIM4D
            WRITE(NULOUT,FMT='(1X,'' TOTAL DIST. FUNCTION ON FILE '',
     &          A16,2X,'' AT SIMUL = '',I4)') CLFUNC,NSIM4D
            CALL LFIECR(IREP,NFFUNC,CLFUNC,PZF,1)
          ENDIF
        ENDIF
      ENDIF

      DEALLOCATE (ZFBCOSTG)
      DEALLOCATE (ZFCCOSTG)

!     ---------------------------------------------------------------

      RETURN
      END SUBROUTINE EVCOST
