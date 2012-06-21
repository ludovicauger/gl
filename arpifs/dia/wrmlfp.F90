SUBROUTINE WRMLFP(CDCONF)

!**** *WRMLFP*  - writes out the model level and sfc fields in GRIB

!     Purpose.
!     --------
!     Write out the model level and sfc fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLFP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation
!        - spectral part would only work if input-resol = output resol
!          for vertical and horizontal resolution
!        - surface fields pp. without any fluxes ...

!     Externals.   MODMSEC - modify GRIB headers, output resolution
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Nils Wedi *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-02-20 adapted from WRMLPPG,WRHFPG
!       R. El Khatib (98-10-05) : calling sequence to extfpf
!       D.Dent       (99-05-05) : allow different field code lists
!       D.Dent       (99-05-05) : constrain physical range for cloud fields
!                                 enable budget values
!       R. El Khatib 99-02-03   : FPSPNORM
!       R. El Khatib 99-03-09   : Simplify fullpos control
!       J. Teixeira (99-03-26)  : Surface tiling
!       D.Dent       (00-01-10) : pass first dimension to FPSPNORM
!       T. Stockdale (00-02-16) : seasonal stream / local use 15
!       D. Dent       00-04-12  : Support for computation of 
!                                 potential temperature
!       R. El Khatib  99-12-28  : remove poles rows
!       D.Dent        00-09-01  : convert from MPE to MPL
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!    R. El Khatib : 01-04-10 Enable post-processing of filtered spectra
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!       D.Dent       (02-05-15) : remove reference to extra field 099
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMMP    , ONLY : NPRCIDS  ,LSPLITOUT,MYPROC   ,MYSETV   ,&
            &NSTROUT  ,NFLDOUT  ,MYSETW   ,NPROCM   ,NUMLL    ,&
            &NPTRLL   ,NBSETLEV ,NVMODIST ,NBSETSP  ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NSTOP    ,&
            &NPROC    ,NPRTRW   ,LFDBOP  ,LOBSC1
USE YOMCT3   , ONLY : NSTEP
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMDIM   , ONLY : NPROMA   ,NSPEC2   ,NUMP     ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPQ    ,NSMAX
USE YOMFPDIM , ONLY : NFPFBUF
USE YOMDYN   , ONLY : TSTEP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNPL    ,CFNRF    ,&
            &CFNAN    ,CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,&
            &CFNCGL   ,LINC     ,NFDBREF  ,NLPATH
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NGPTOT   
USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,&
            &LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,&
            &LTWCGL
USE YOMGRB   , ONLY : NSEC0     ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
            &NSEC4    ,NSEC2GG  ,&
            &MSEC0    ,MSEC1    ,MSEC2GG  ,MSEC3    ,MSEC4    ,&
            &SSEC3    ,SSEC2    ,NLOCGRB  ,&
            &NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBAT   ,&
            &NGRBBV   ,NGRBZ    ,NGRBT    ,NGRBU    ,NGRBV    ,&
            &NGRBQ    ,NGRBSP   ,NGRBW    ,NGRBTCW  ,NGRBTCWV ,&
            &NGRBVO   ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,NGRBCP   ,&
            &NGRBSF   ,NGRBMSL  ,NGRBLNSP ,NGRBD    ,NGRBR    ,&
            &NGRBSDOR ,NGRBISOR ,NGRBANOR ,NGRBSLOR ,NGRBTCC  ,&
            &NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSWL2 ,&
            &NGRBLSM  ,NGRBSR   ,NGRBAL   ,NGRBE    ,NGRBSWL3 ,&
            &NGRBCCC  ,NGRBLCC  ,NGRBMCC  ,NGRBHCC  ,NGRBSRC  ,&
            &NGRBVEG  ,NGRBO3   ,NGRBRO   ,NGRBTCO3 ,&
            &NGRBIEWS ,NGRBINSS ,NGRBISHF ,NGRBIE   ,NGRBLSRH ,&
            &NGRBSWL4 ,NGRBCSF  ,NGRBLSF  ,NGRBFAL  ,NGRBFSR  ,&
            &NGRBFLSR ,NGRBCLWC ,NGRBCIWC ,NGRBCC   ,NGRBBLH  ,&
            &NGRB149  ,NGRB150  ,NGRB153  ,NGRB154  ,&
            &NGRB241  ,NGRB242  ,NGRB249  ,&
            &NGRBCVL  ,NGRBCVH  ,NGRBTVL  ,NGRBTVH,&
            &NGRBTH   ,NGRB10FG ,&
            &NGRBMX2T ,NGRBMN2T ,NSTREAM  ,NSYSTEM  ,NMETHOD
USE YOMCST   , ONLY : RG  ,RDAY
USE YOMNMIA  , ONLY : NVMODT   ,NTIDL    ,NTIDMAX  ,LNMIRQ   ,LEXTIDE
USE YOMNMIB  , ONLY : TIDE
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMAFN   , ONLY : TFP_DYNDS  ,MNAMPDS
USE YOMFPC   , ONLY : CFPFMT   ,MFP3DFS  ,MFP2DF   ,MFPPHY   ,&
            &NFP3DFS  ,NFP2DF   ,NFPPHY   ,NFPCFU   ,NFPXFU   ,&
            &LFIT2D   ,LFITS    ,LFPSPEC
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGPL  ,NFPRGPG  ,NFPRGPLX
USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
USE YOMFP4L  , ONLY : NDYNFPL  ,NFLDFPL  ,NFPSPBG  ,LFPSRFL  ,RFPSLEVG ,&
           &LFPSSRFG ,NFPSFLDG ,NFPSPBL  ,NFPSSETG ,NFPSLOCG ,RLEVFPL
USE PTRFP4   , ONLY : NFLDFPP
USE YOMFPSP  , ONLY : SPBFP
USE YOMFPSC2 , ONLY : NFPROMAL
USE YOECLDP  , ONLY : RLMIN    ,RAMIN
USE YOMSKF   , ONLY : MSKFVEC  ,LTWSKFY  ,LTWSKFZ
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RDAW
USE GRIDPOINT_BUFFERS

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISRCHEQ


CHARACTER*1 CDCONF
CHARACTER CLFPFN2*30
CHARACTER*1 CLMODE,CLP
REAL_B :: ZFPDAT((NFPMAX(1)+1)*(NFPMAX(1)+2))
REAL_B,ALLOCATABLE :: ZREAL(:,:)
REAL_B :: ZBUF (NFPRGPG)
REAL_B :: ZSD(NFPSPBG)

REAL_B ,ALLOCATABLE    :: ZPTRFLD(:,:)
INTEGER_M,ALLOCATABLE  :: IFLDPTU(:),IGRIBU(:),ILEVELU(:)
INTEGER_M,ALLOCATABLE  :: ISKIPU(:)
INTEGER_M,ALLOCATABLE  :: IFLDGB(:),IFLDPT(:)
INTEGER_M,ALLOCATABLE  :: IGRIBIOSH(:,:)
INTEGER_M,ALLOCATABLE  :: IGRIBIOGG(:,:)
INTEGER_M :: IGRIB(2*(NFPMAX(1)+1)*(NFPMAX(1)+2))
INTEGER_M :: IGRIG(NFPRGPG)

INTEGER_M :: ISEC0(SIZE(NSEC0)),ISEC1(SIZE(NSEC1)),ISEC2SP(SIZE(NSEC2SPM))
INTEGER_M :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))
INTEGER_M :: ISEC2GG(MAX(SIZE(NSEC2GG),SIZE(MSEC2GG)))

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAUX3, IBIT, IBSET, IBYTE, &
             &ICODE, IDAYTD, &
             &IDIM, IDIV, IDIVTYPE, IEND, IERR, &
             &IF, IFIELDST, IFLD, &
             &IFLDOUT, IFLDSCH, IFNLEN, IGGMAX, &
             &IGRIBCD, IHOURTD, II, IINC, &
             &IJUMP, ILEN, ILENCH, ILENF, &
             &ILENG, ILENIN, ILENLO, ILENRE, ILEV, &
             &ILEVEL, ILOCLV, &
             &IMAXDYFLD, IMAXFLD, IMAXLOOP, &
             &IMAXPTS, IMONTHTD, IMSL, IMSLTYPE, &
             &IMTS, IO3, IO3TYPE, IPARAM, &
             &IPT, IPTFLD, IQ, IQTYPE, IRCV, &
             &IRET, IRHUM, IRHUMTYPE, IROUND, IRSERV, &
             &ISKIP, ISND, ISP, ISPA2, &
             &ISPA2L, ISPA3, ISPEC2, ISPECG, ISPTYPE, &
             &ILNSP, ILNSPTYPE, ITH, ITHTYPE, &
             &IST, ISTAT, IT, ITAG, ITTYPE, &
             &ITYPE, IU, IUAGG, IUGG, IULFP2, IUNITGG, &
             &IUSH, IUTYPE, IV, IVOR, IVORTYPE, IVTYPE, &
             &IVV, IVVTYPE, IWORD, IYEARTD,  IFF, &
             &IZ, IZTYPE, IZZ, J, JA, JF, JFLD, &
             &JFLOOP, JI, JL, JLEV, JNM, JSCAN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCC, LLCLWC, LLDAT, LLDIV, LLDYN,&
           &LLGEOP, LLIWC, LLMSLP, LLO3, LLPAR, &
           &LLPHY, LLRHUM, LLSHUM, LLSP, LLSURF, LLTEMP, &
           &LLUPPER, LLUWND, LLVOR, LLVWND, LLWRITETIDAL, &
           &LLWWND, LLLNSP,  LLTH

!     LOCAL REAL SCALARS
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZMEAN, ZSCALE, ZZSCALE

#include "fcttim.h"

INTERFACE
#include "pregrbenc.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

IF( NFPCT0 <= 0 ) LSPLITOUT=.FALSE.

IF (CDCONF == 'E') THEN
  CLP='P'
ELSEIF (CDCONF == 'U') THEN
  CLP='H'
ELSEIF (CDCONF == 'Y') THEN
  CLP='V'
ELSEIF (CDCONF == 'M') THEN
  CLP='T'
ELSEIF (CDCONF == 'Z') THEN
  CLP='S'
ENDIF

ISPECG=(NFPMAX(1)+1)*(NFPMAX(1)+2)/2
ISPEC2  = NSPEC2

ILENF =ISPECG*2
ILENG = NFPRGPG

!     *  COMPUTE FIELD POINTERS

LLDYN=CDCONF == 'E'.OR.CDCONF == 'U'.OR.CDCONF == 'Y'.OR.&
      &CDCONF == 'M'.OR.CDCONF == 'Z'
LLPHY=CDCONF == 'I'

IMAXDYFLD=NDYNFPL
IMAXFLD= NDYNFPL

IF (LLDYN.AND.(NFP3DFS+NFP2DF) > 0) THEN
  ALLOCATE(IFLDPTU(IMAXDYFLD))
  ALLOCATE(IGRIBU(IMAXDYFLD))
  ALLOCATE(ILEVELU(IMAXDYFLD))
  ALLOCATE(ISKIPU(IMAXDYFLD))
  IF( LFITS ) THEN
    ALLOCATE(IGRIBIOSH(4,NFPSPBG+1))
  ENDIF
ENDIF

IF (LLPHY.AND.(NFPPHY+NFPCFU+NFPXFU) > 0) THEN
  ALLOCATE(IFLDGB(NFPFBUF))
  ALLOCATE(IFLDPT(NFPFBUF))
ENDIF

!*       1.1   PREPARE FDB

IF(LFDBOP) THEN
  CALL PREPFDB
ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------

!*       2.1   EXTRACT AND COPY SPECTRAL FIELDS
!              --------------------------------

IF (NFPSPBG > 0.AND.LFITS.AND.CFPFMT == 'MODEL'.AND.LLDYN) THEN

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level 
!   3 - bset to send this field
!   4 - local level for sending bset

  DO JF=1,NFPSPBG
    IGRIBIOSH(1,JF)=TFP_DYNDS(NFPSFLDG(JF))%IGRIB
    IF(LFPSSRFG(JF)) THEN
      IGRIBIOSH(2,JF)=1  !Always level 1 for surface model fields
    ELSE
      IGRIBIOSH(2,JF)=NINT(RFPSLEVG(JF))
    ENDIF
    IGRIBIOSH(3,JF)=NFPSSETG(JF)
    IGRIBIOSH(4,JF)=NFPSLOCG(JF)
  ENDDO
  ALLOCATE(ZPTRFLD(ISPEC2,NFPSPBL))
  IFF=0
  DO JF=1,NFPSPBG
    IBSET  = IGRIBIOSH(3,JF)
    IF( IBSET == MYSETV )THEN
      IFF=IFF+1
      ILOCLV = IGRIBIOSH(4,JF)
      DO JNM=1,ISPEC2
        ZPTRFLD(JNM,IFF)=SPBFP(ILOCLV,JNM)
      ENDDO
    ENDIF
  ENDDO

! Compute and write out spectral norms
  WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
  CALL FPSPNORM(SPBFP,NFPSPBL,NFPSPBG,1,NFPSSETG,NFPSLOCG,ZSD)
  IF (MYPROC == 1) THEN
    DO JF=1,NFPSPBG
      IGRIBCD = IGRIBIOSH(1,JF)
      ILEVEL = IGRIBIOSH(2,JF)
      IBSET  = IGRIBIOSH(3,JF)
      ILOCLV = IGRIBIOSH(4,JF)
      ZMEAN=ZSD(JF)
      LLSURF=LFPSSRFG(JF)
      LLUPPER=.NOT.LLSURF
      IF (LLUPPER) THEN
        WRITE(NULOUT,FMT='(1X, A1,I5.5,I3.3,'' : '',E21.15)') CLP,ILEVEL,&
         &IGRIBCD,ZMEAN
      ELSEIF(LLSURF) THEN
        WRITE(NULOUT,FMT='(1X, I3.3,'' : '',E21.15)')IGRIBCD,ZMEAN
      ENDIF
    ENDDO
  ENDIF
  
!  Gather global fields and write out

  CALL WROUTSPGB(ZPTRFLD,NFPSPBG,IGRIBIOSH,'m')
  DEALLOCATE(ZPTRFLD)

ENDIF

!      -----------------------------------------------------------
!*           write spectral gribheader in output-resolution 
!            in preparation of NFPCT0.EQ.0

IF( NFPCT0 < 0 ) THEN
  IF( MYPROC == 1 ) THEN
    ILEN=INDEX(CFNPL,' ')-1
    CLFPFN2='SH'//CFNPL(3:ILEN)
    CALL PBOPEN(IULFP2,CLFPFN2,'w',IRET)
    IF (IRET < 0) THEN
      WRITE(NULERR,'(''ERROR OPENING FILE'',A16)')CLFPFN2,IRET
      CALL ABOR1('WRMLFP')
    ENDIF

    DO JI=1,ILENF
      ZFPDAT(JI) = _ONE_
    ENDDO
    CALL PREGRBENC(NGRBT,1,'SH','ML',&
     & ISEC0,ISEC1,ISEC2SP,ISEC3,ISEC4,&
     & ZFPDAT)
    CALL GRIBEX(ISEC0,ISEC1,ISEC2SP,SSEC2,ISEC3,SSEC3,ISEC4,&
     &ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
! for T21
    IWORD=MAX(IWORD,1024)

    IF (IERR > 0) THEN
      WRITE(NULERR,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
      CALL ABOR1(' PB IN WRMLFP (GRIBEX) ')
    ENDIF

    CALL PBWRITE(IULFP2,IGRIB,IWORD*NINTLEN,IERR)
    IF (IERR < 0) THEN
      WRITE(NULERR,'(A,I3)')' RETURN CODE FOR PBWRITE',IERR
      CALL ABOR1('WRMLFP: PBWRITE ')
    ENDIF

    CALL PBCLOSE(IULFP2,IERR)
    IF( IERR /= 0 )THEN
      CALL ABOR1(' WRMLFP: SH ERROR ON PBCLOSE')
    ENDIF

    WRITE(NULOUT,*) ' SH GRIBHEADER WRITTEN '
  ENDIF
ENDIF

!      -----------------------------------------------------------
!*           write gridpoint gribheader in output-resolution 
!            in preparation of NFPCT0.EQ.0

IF( NFPCT0 < 0 ) THEN
  IF( MYPROC == 1 ) THEN
    ILEN=INDEX(CFNPL,' ')-1
    CLFPFN2='GG'//CFNPL(3:ILEN)
    CALL PBOPEN(IULFP2,CLFPFN2,'w',IRET)
    IF (IRET < 0) THEN
      WRITE(NULERR,'(''ERROR OPENING FILE'',A16)')CLFPFN2,IRET
      CALL ABOR1('WRMLFP')
    ENDIF

    DO JI=1,ILENG
      ZBUF(JI) = _ONE_
    ENDDO

    CALL PREGRBENC(NGRBT,1,'GG','ML',&
     & ISEC0,ISEC1,ISEC2GG,ISEC3,ISEC4,&
     & ZBUF)
    CALL GRIBEX(ISEC0,ISEC1,ISEC2GG,SSEC2,ISEC3,SSEC3,ISEC4,&
     &ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)
! for T21
    IWORD=MAX(IWORD,1024)

    IF (IERR > 0) THEN
      WRITE(NULERR,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
      CALL ABOR1(' PB IN WRMLFP (GRIBEX) ')
    ENDIF

    CALL PBWRITE(IULFP2,IGRIG,IWORD*NINTLEN,IERR)
    IF (IERR < 0) THEN
      WRITE(NULERR,'(A,I3)')' RETURN CODE FOR PBWRITE',IERR
      CALL ABOR1('WRMLFP: PBWRITE ')
    ENDIF

    CALL PBCLOSE(IULFP2,IERR)
    IF( IERR /= 0 )THEN
      CALL ABOR1(' WRMLFP: GG ERROR ON PBCLOSE')
    ENDIF

    WRITE(NULOUT,*) ' GG GRIBHEADER WRITTEN '
  ENDIF
ENDIF

!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------


IF ( LLPHY.AND.(.NOT.(LTWBGV.OR.LTWCGL.OR.LTWSKFY.OR.LTWSKFZ).AND.&
    &((LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.NCONF == 131)) ) THEN



!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT


  IPT     = 0
  IGGMAX=0
  IMAXFLD=NFPFBUF
  ALLOCATE(IGRIBIOGG(2,IMAXFLD))
  DO JFLD=1,IMAXFLD

    IFLD  = NFLDFPP(JFLD)
    IGRIBCD = MNAMPDS(IFLD)

    LLPAR=NFPFBUF > 0.AND.JFLD > 0.AND.JFLD <= NFPFBUF

    IF( LLPAR ) THEN
      IGRIBCD = MNAMPDS(IFLD)
      IF( NFPPHY /= 0 .AND. ISRCHEQ(NFPPHY,MFPPHY,1,IGRIBCD) <= NFPPHY ) THEN
! skip writing out as this is done in lagged mode ...
        IF((IGRIBCD == NGRBTCC ).OR.(IGRIBCD == NGRB10U ).OR.&
         &(IGRIBCD == NGRB10V ).OR.(IGRIBCD == NGRB2T  ).OR.&
         &(IGRIBCD == NGRB2D  ).OR.(IGRIBCD == NGRBCCC ).OR.&
         &(IGRIBCD == NGRBLCC ).OR.(IGRIBCD == NGRBMCC ).OR.&
         &(IGRIBCD == NGRBHCC ).OR.(IGRIBCD == NGRBBLH ).OR.&
         &(IGRIBCD == NGRBIEWS).OR.(IGRIBCD == NGRBINSS).OR.&
         &(IGRIBCD == NGRBISHF).OR.(IGRIBCD == NGRBIE  ).OR.&
         &(IGRIBCD == NGRBBV  ).OR.(IGRIBCD == NGRBFAL ).OR.&
         &(IGRIBCD == NGRBMSL ).OR.(IGRIBCD == NGRBFSR ).OR.&
         &(IGRIBCD == NGRBFLSR).OR.(IGRIBCD == NGRBTCW ).OR.&
         &(IGRIBCD == NGRBTCWV).OR.(IGRIBCD == NGRBTCO3).OR.&
         &(IGRIBCD == NGRB149).OR.(IGRIBCD == NGRB150).OR.&
         &(IGRIBCD == NGRB153).OR.(IGRIBCD == NGRB154).OR.&
         &(IGRIBCD == 194).OR.(IGRIBCD == NGRB241).OR.&
         &(IGRIBCD == NGRB242).OR.(IGRIBCD == NGRB249))&
         &THEN
          CYCLE
        ENDIF

        IF( NFPCT0 < 0 ) THEN
! skip writing out of climate fields
          IF((IGRIBCD == NGRBSDOR).OR.(IGRIBCD == NGRBISOR).OR.&
           &(IGRIBCD == NGRBANOR).OR.(IGRIBCD == NGRBSLOR).OR.&
           &(IGRIBCD == NGRBLSM).OR.(IGRIBCD == NGRBSR).OR.&
           &(IGRIBCD == NGRBCVL).OR.(IGRIBCD == NGRBCVH).OR.&
           &(IGRIBCD == NGRBTVL).OR.(IGRIBCD == NGRBTVH).OR.    &
           &(IGRIBCD == NGRBAL).OR.(IGRIBCD == NGRBLSRH)) THEN
            CYCLE
          ENDIF
        ENDIF
        IGGMAX = IGGMAX+1
        IGRIBIOGG(1,IGGMAX) = IGRIBCD
        IGRIBIOGG(2,IGGMAX) = 0
        IFLDPT(IGGMAX) = JFLD
        IFLDGB(IGGMAX) = IGRIBCD
      ELSE
        WRITE(NULOUT,'(A,I3.3)')&
         &' FIELD IN BUFFER BUT PP NOT REQUESTED ...',IGRIBCD           
      ENDIF
    ENDIF

  ENDDO

  IJUMP = MIN(NFPRGPL,NFPROMAL)
  ALLOCATE(ZREAL(NFPRGPL,IGGMAX))

  IFIELDST = IPT

  DO JF=1,IGGMAX
    IGRIBCD = IGRIBIOGG(1,JF)

    II=0
    DO IST=1,NFPRGPL,IJUMP
      IEND  = MIN(IST+IJUMP-1,NFPRGPL)
      ISKIP = IEND-IST+1
      DO J=IST,IEND
        ZREAL(J,JF) = GPFPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
      ENDDO
      II = II+NFPFBUF
    ENDDO

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

    ZD1 = RDAW(1)
    ZD2 = RDAW(2)
    ZD3 = RDAW(3)
    ZD4 = RDAW(4)
    IF    (IFLDGB(JF) == NGRBSWL1 ) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD1)
    ELSEIF(IFLDGB(JF) == NGRBSD  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBLSP ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBCP  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBSF  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBSWL2) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD2)
    ELSEIF(IFLDGB(JF) == NGRBSR  ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IFLDGB(JF) == NGRBE   ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBSWL3) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD3)
    ELSEIF(IFLDGB(JF) == NGRBSRC ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBRO  ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBSWL4) THEN
      ZSCALE = _ONE_/(RHOH2O*ZD4)
    ELSEIF(IFLDGB(JF) == NGRBCSF ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBLSF ) THEN
      ZSCALE = _ONE_/RHOH2O
    ELSEIF(IFLDGB(JF) == NGRBFSR ) THEN
      ZSCALE = _ONE_/RG
    ELSEIF(IFLDGB(JF) == NGRBSDOR) THEN
      ZSCALE = _ONE_/RG
    ELSE
      ZSCALE = _ONE_
    ENDIF
    IF(ZSCALE /= _ONE_) THEN
      DO J=1,NFPRGPL
        ZREAL(J,JF) = ZREAL(J,JF)*ZSCALE
      ENDDO
    ENDIF
  ENDDO

!  Gather global fields and write out
  IF(IGGMAX > 0) THEN
    CLMODE='w'
    CALL WROUTGPGB(ZREAL,NFPRGPL,NFPRGPG,NFPRGPLX,IGGMAX,IGRIBIOGG,'s',CLMODE)
  ENDIF
  DEALLOCATE(ZREAL)
  DEALLOCATE(IGRIBIOGG)

ENDIF


!      -----------------------------------------------------------

!*       5.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------
IF( LSPLITOUT.OR.NFPCT0 == 0 )THEN
  CLMODE = 'w'
ELSE
  CLMODE = 'a'
ENDIF

IF (LLDYN.AND.(NFP3DFS+NFP2DF) > 0) THEN



!*       5.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  ILEV=0
  IFF = 0
  DO JFLD=1,NDYNFPL

    IFLD=NFLDFPL(JFLD)
    LLSURF=LFPSRFL(JFLD)
    LLUPPER=.NOT.LLSURF
    ILEVELU(JFLD)=NINT(RLEVFPL(JFLD))
    IGRIBU (JFLD) = TFP_DYNDS(IFLD)%IGRIB
    IFLDPTU(JFLD) = JFLD

    IGRIBCD=IGRIBU(JFLD)
    IF( LLUPPER ) THEN
      IF((NFP3DFS /= 0 .AND. ISRCHEQ(NFP3DFS,MFP3DFS,1,IGRIBCD) > NFP3DFS)&
       &.AND..NOT.( NFPCT0 < 0 )) THEN
        WRITE(NULOUT,'(A,I3.3)')&
         &' FIELD IN BUFFER BUT PP NOT REQUESTED ...',IGRIBCD
        ISKIPU(JFLD) = 1
      ELSE
        IFF = IFF+1
        ISKIPU (JFLD) = 0
      ENDIF
    ELSE
      IF( ((IGRIBCD == NGRBLNSP).OR.(IGRIBCD == NGRBSP).OR.&
       &(IGRIBCD == NGRBZ).OR.(IGRIBCD == NGRBMSL).AND.LFIT2D).AND.&
       &.NOT.(NFPCT0 < 0) ) THEN
        WRITE(NULOUT,'(A,I3.3)')&
         &' FIELD CONSIDERED SPECTRAL ONLY ... SKIPPED PAR=',IGRIBCD
        ISKIPU(JFLD) = 1
      ELSE
        IFF = IFF+1
        ISKIPU(JFLD) = 0
      ENDIF
    ENDIF

  ENDDO

  IFIELDST = NDYNFPL

  IF( CFPFMT == 'GAUSS' ) THEN
    IJUMP = MIN(NFPRGPL,NFPROMAL)
    IMAXPTS=NFPRGPL
  ELSE
    IJUMP = MIN(NGPTOT,NPROMA)
    IMAXPTS=NGPTOT
    IF( .NOT. ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF).AND.(IFIELDST>0)) THEN
      CALL ABOR1('WRMLFP:GAUXBUF NOT ALLOCATED')
    ENDIF
    IF( .NOT. GAUXBUF%LFILLED.AND.(IFIELDST>0)) THEN
      CALL ABOR1('WRMLFP:GAUXBUF NOT FILLED')
    ENDIF
  ENDIF

!     Loop over all fields

  ALLOCATE(ZREAL(NFPRGPL,IFF))
  ALLOCATE(IGRIBIOGG(2,IFF))

  IFF = 0
  DO JF=1,IFIELDST
    IGRIBCD = IGRIBU(JF)
    ILEVEL  = ILEVELU(JF)
    IF( ISKIPU(JF) /= 1 ) THEN
      IFF =IFF+1
      IGRIBIOGG(1,IFF) = IGRIBCD
      IGRIBIOGG(2,IFF) = ILEVEL
      II=0
      DO IST=1,IMAXPTS,IJUMP
        IEND=MIN(IST+IJUMP-1,IMAXPTS)
        ISKIP=IEND-IST+1
        IF( CFPFMT == 'GAUSS' ) THEN
          DO J=IST,IEND
            ZREAL(J,IFF) = GDFPBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
          ENDDO
        ELSE
          DO J=IST,IEND
!mf This needs changing. Gridpoint buffers should be accessed using SC2RDG.
            ZREAL(J,IFF) = GAUXBUF%GPBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
          ENDDO
        ENDIF
        II=II+IMAXDYFLD
      ENDDO

!*             SCALE FIELDS
!               prevent small values falling outside physical range

      IF(IGRIBCD == NGRBCC) THEN
        ZSCALE = RAMIN
      ELSEIF(IGRIBCD == NGRBCLWC) THEN
        ZSCALE = RLMIN
      ELSEIF(IGRIBCD == NGRBCIWC) THEN
        ZSCALE = RLMIN
      ELSE
        ZSCALE = _ONE_
      ENDIF
      IF(ZSCALE /= _ONE_) THEN
        ZZSCALE = _ONE_/ZSCALE
        DO J=1,NFPRGPL
          IZZ = ZREAL(J,IFF)*ZZSCALE
          ZREAL(J,IFF) = IZZ*ZSCALE
        ENDDO
      ENDIF
    ENDIF
  ENDDO
  IGGMAX = IFF

!  Gather global fields and write out
  IF(IGGMAX > 0) THEN
    CALL WROUTGPGB(ZREAL,NFPRGPL,NFPRGPG,NFPRGPLX,IGGMAX,IGRIBIOGG,'m',CLMODE)
  ENDIF
  DEALLOCATE(ZREAL)
  DEALLOCATE(IGRIBIOGG)
ENDIF

!     ---------------------------------------------------------------

IF (LLDYN.AND.(NFP3DFS+NFP2DF) > 0) THEN
  DEALLOCATE(IFLDPTU)
  DEALLOCATE(IGRIBU)
  DEALLOCATE(ILEVELU)
  DEALLOCATE(ISKIPU)
  IF( LFITS ) THEN
    DEALLOCATE(IGRIBIOSH)
  ENDIF
ENDIF

IF (LLPHY.AND.(NFPPHY+NFPCFU+NFPXFU) > 0) THEN
  DEALLOCATE(IFLDGB)
  DEALLOCATE(IFLDPT)
ENDIF

!     ---------------------------------------------------------------

END SUBROUTINE WRMLFP


