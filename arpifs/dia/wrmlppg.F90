SUBROUTINE WRMLPPG(CDCONF)

!**** *WRMLPPG*  - writes out the model level fields in GRIB

!     Purpose.
!     --------
!     Write out the model level fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLPPG(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   MODNSEC - modify GRIB headers
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-20 (From WRMLPP, exclude ARPEGE files)
!       Modified : 94-04-26 M.Hamrud (introduction of MODNSEC)
!       Modified : 94-06-13 C.Temperton (spectral RT option)
!       Modified : 94-06-20 M.Hamrud ( upper air grid-point file)
!       Modified : 95-02-08 M.Fisher (write random background vectors
!                                     and eigenvectors of the Hessian)
!       Modified : 95-06-06 L.Isaksen (Reordering of spectral arrays)
!       Modified : 95-10-20 M.Hamrud (Interface block for EXTGPF)
!       Modified : 95-10-20 M.Hamrud (Merge with DM version)
!       Modified : 96-03    A. Untch (grid-point prognostic ozone (EC))
!       Modified : 96-10-09 F. Rabier (add timestep in PP of increments)
!       Modified : 97-01-31 M. Fisher write vectors for the SKF
!       Modified : 97-10-14 G. Mozdzynski support mpi-io
!       Modified : 98-06-03 E. Holm (spectral prognostic ozone (EC))
!       Modified : 99-05-06 D.Dent  (constrain cloud field range)
!    R. El Khatib : 99-12-28 remove poles rows
!       Modified : 00-02-16 T. Stockdale (seasonal stream)
!       Modified : 99-03-26 P. Viterbo (surface tiling)
!       Modified : 00-09-01 D.Dent: convert from MPE to MPL
!       Modified : 00-12-21 G.Mozdzynski: perform grib encoding in
!                                         parallel for NOUTTYPE=1
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,MYSETV   ,&
            &NSTROUT  ,NFLDOUT  ,NOUTTYPE ,NPROCM   ,NUMLL    ,&
            &NPTRLL   ,NBSETLEV ,NVMODIST ,NBSETSP  ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMTAG   , ONLY : MTAGDISTSP ,MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NSTOP    ,NPROC    ,&
            &NPRTRW   ,LSPRT    ,LOBSC1   ,&
            &NSTEPINI
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NDGLG     ,NFLEVG   ,NFTHER   ,&
            &NPROMA   ,NFGPUA   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,&
            &NS3D     ,NS2D     ,NDGSA   ,&
            &LGPUA    ,LGPQ     ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPO3
USE YOMGC    , ONLY : OROG
USE YOMDPHY  , ONLY : NGP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,SPSP     ,SPOR
USE YOMDYN   , ONLY : TSTEP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNRF    ,CFNAN    ,&
            &CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,CFNCGL   ,&
            &CFNSKFY  ,CFNSKFZ  ,LINC     ,NFDBREF  ,NLPATH
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT   ,NGPTOTG
USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,&
            &LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,&
            &LTWCGL
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NLOCGRB  ,&
            &NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBAT   ,&
            &NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,NGRBSWL1 ,&
            &NGRBSD   ,NGRBLSP  ,NGRBCP   ,NGRBSF   ,NGRBLNSP ,&
            &NGRBD    ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,NGRBE    ,&
            &NGRBSWL3 ,NGRBSRC  ,NGRBO3   ,NGRBRO   ,NGRBSWL4 ,&
            &NGRBCSF  ,NGRBLSF  ,NGRBFSR  ,NGRBCLWC ,NGRBCIWC ,&
            &NGRBCC   ,NGRBMX2T ,NGRBMN2T ,NSTREAM  ,NSYSTEM  ,&
            &NMETHOD
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMPPC   , ONLY : M2DGGP   ,M3DSPM   ,M3DGGM   ,NO2DGG   ,&
            &NO3DSPM  ,NO3DGGM  ,LRSUP
USE YOMNMIA  , ONLY : NVMODT   ,NTIDL    ,NTIDMAX  ,LNMIRQ   ,LEXTIDE
USE YOMNMIB  , ONLY : TIDE
USE YOMGPUAB , ONLY : GPUABUF
USE YOMSKF   , ONLY : MSKFVEC  ,LTWSKFY  ,LTWSKFZ
USE YOECLDP  , ONLY : RLMIN    ,RAMIN
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RDAW
USE MPL_MODULE


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISETVALFDB
INTEGER_M, EXTERNAL :: ISRCHEQ
INTEGER_M, EXTERNAL :: IWRITEFDB


CHARACTER*1 CDCONF
CHARACTER CLFNSH*210,CLFNRF*30,CLFANA*30,CLR1*5,CLR2*4
CHARACTER CLFBGV*30
CHARACTER CLFCGL*30
CHARACTER CLFSKF*30
CHARACTER CLFNGG*30
CHARACTER CLFGRA*30
CHARACTER CLFINC*30
CHARACTER CLBL0*8,CLDATA*1,CLPAR*3,CLEVEL*4
CHARACTER CLSYSTEM*5, CLMETHOD*5, CLENSNUM*5
REAL_B :: ZFPDAT(NSPEC2G)
REAL_B :: ZFPDAT1(NSPEC2G)
REAL_B :: ZREAL(NGPTOTG)
REAL_B :: ZBUF (NGPTOTG)
REAL_B, ALLOCATABLE :: ZGP(:,:)
INTEGER_M :: IGRIB(2*NSPEC2G),IGRIG(NGPTOTG)
INTEGER_M :: IFLDPT(NGP)
INTEGER_M :: IFLDGB(NGP)
INTEGER_M :: IFLDPTU(NFGPUA),IGRIBU(NFGPUA),ILEVELU(NFGPUA)
INTEGER_M :: ISENDU(NFGPUA)
INTEGER_M :: IBLO1(18),IDDR(30)
INTEGER_M :: IGRIBIOGG(2,NO2DGG+1)
INTEGER_M :: IGRIBIOSH(5,NS3D*NFLEVG+NS2D)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, IBIT, IBSET, IBYTE, ICODE, ICOUNT, &
             &IDAY, IDAYTD, IDIM, IEF, IEND, IERR, &
             &IF, IFIELDST, IFLDOUT, IFOUND, IFPT, IGGMAX, &
             &IGRIBCD, IHOUR, IHOURTD, &
             &II, IINC, IJUMP, ILEN, ILENCH, ILENF, ILENG, &
             &ILENIN, ILENLO, ILENRE, ILEVEL, ILEVELO, &
             &ILEVLC, ILOCLV, ILPT, IMIN, IMONTHTD, &
             &IMTS, IND, INF, INUMFLD, IPAR, IPARAM, IPARAMO, &
             &IPCT, IPOS, IPROCA, IPT, IPTA, IPTI, IPTL, &
             &IPTO3, IPTQ, IPTS, IRCV, IROUND, IRSERV, &
             &ISEC, ISHMAX, ISND, ISP, IST, ISTAT, &
             &ITAG, IVAR, IWORD, IYEARTD, &
             &IZZ, J, JA, JCODE, JF, JFLOOP, &
             &JGL, JL, JLEV, JM, JN, JROF, JSTGLO, JVAR, IMUL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDAT, LLWRITETIDAL, LLWRSURF

!     LOCAL REAL SCALARS
REAL_B :: ZSCALE, ZZSCALE, ZD1, ZD2, ZD3, ZD4

LOGICAL :: LLCOM
INTEGER_M :: IDIMG, INFL, INFD(NPROC), IFLDOFF(NPROC)

#include "fcttim.h"

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

ISEC  = NSTEP*TSTEP
IHOUR = ISEC/3600
IMIN  = (ISEC-IHOUR*3600)/60
IDAY  = IHOUR/24
ILENF = NSPEC2G
ILENG = NGPTOTG

!*       1.1   PREPARE FDB

IF(NOUTTYPE == 2) THEN
   CALL PREPFDB
ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------

IF(NOUTTYPE == 2.AND.NO3DSPM /= 0) THEN
  ISTAT = ISETVALFDB(NFDBREF,'repr','sh')
  ISTAT = ISETVALFDB(NFDBREF,'levt','m')
ENDIF


!*       2.1 Build list of spectral fields to be output

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to send this field
!   4 - local level for sending bset
!   5 - processor directed to perform grib output

ISHMAX = 0
IF(NO3DSPM > 0) THEN

!     VORTICITY.

  IGRIBCD = NGRBVO
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
  ENDIF

!     DIVERGENCE.

  IGRIBCD = NGRBD
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
  ENDIF


!     THERMODYNAMIC VARIABLES.

!     Skip postprocessing of temperature if the spectral variable is RT

  IF (LSPRT) THEN
    IVAR = 2
  ELSE
    IVAR = 1
  ENDIF
  DO JVAR=IVAR,NFTHER
    IF (JVAR == 1) THEN
      IPAR = NGRBT
    ELSEIF (JVAR == 2) THEN
      IPAR = NGRBQ
    ELSEIF (JVAR == 3.AND. LSPO3) THEN
      IPAR = NGRBO3
    ELSE
      IPAR = 999
    ENDIF

    IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IPAR) <= NO3DSPM) THEN
      DO JLEV=1,NFLEVG
        ISHMAX = ISHMAX+1
        IGRIBIOSH(1,ISHMAX) = IPAR
        IGRIBIOSH(2,ISHMAX) = JLEV
        IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
        IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
      ENDDO
    ENDIF
  ENDDO

!     SURFACE PRESSURE.

  IGRIBCD = NGRBLNSP
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = IGRIBCD
    IGRIBIOSH(2,ISHMAX) = 1
    IGRIBIOSH(3,ISHMAX) = NBSETSP
    IGRIBIOSH(4,ISHMAX) = 1
  ENDIF

!     SPECTRAL OROGRAPHY.

  IGRIBCD = NGRBZ
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = IGRIBCD
    IGRIBIOSH(2,ISHMAX) = 1
    IGRIBIOSH(3,ISHMAX) = NBSETSP
    IGRIBIOSH(4,ISHMAX) = 1
  ENDIF


!*       2.2  Now determine which nodes will be responsible for
!             performing output using a simple modulo function

  DO J=1,ISHMAX
    IGRIBIOSH(5,J) = MOD(J-1,NSTROUT)+1
  ENDDO

  IF(NOUTTYPE /= 2.AND. ISHMAX > 0 )THEN

!      Open output file

    IF (LTRREF) THEN

      CLR1 = CFNRF(1:5)
      CLR2 = CFNRF(6:9)
      IF (NSTEP < 0) THEN
        WRITE(CLFNRF,'(A5,A4,I7.6)') CLR1,CLR2,NSTEP
      ELSE
        IF (LINC) THEN
          IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
        ELSE
          IINC = NSTEP
        ENDIF
        WRITE(CLFNRF,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
      ENDIF
      CLFNSH=CLFNRF

    ELSEIF(LTWANA) THEN

      CLFANA = CFNAN
      IF (NSTEP < 0) THEN
        CLFANA(10:10) = '-'
        IINC = ABS(NSTEP)
      ELSEIF (NCONF/100 == 1) THEN
        IMTS = NINT(REAL(NSTEP,JPRB)*TSTEP/60._JPRB)
        IINC = (IMTS/60)*100+MOD(IMTS,60)
      ELSE
        IINC = NSTEP
      ENDIF
      WRITE(CLFANA(7:9),'(I3.3)') NSIM4D
      WRITE(CLFANA(11:),'(I6.6)') IINC
      CLFNSH=CLFANA

    ELSEIF(LTWINC) THEN

      CLFINC = CFNIN
      IMTS = NINT(REAL(NSTEP,JPRB)*TSTEP/60._JPRB)
      IINC = (IMTS/60)*100+MOD(IMTS,60)
      WRITE(CLFINC(7:9),'(I3.3)') NSIM4D
      WRITE(CLFINC(11:),'(I6.6)') IINC
      CLFNSH=CLFINC

    ELSEIF(LTWGRA) THEN

      CLFGRA = CFNGR
      IF (NSTEP < 0) THEN
        CLFGRA(10:10) = '-'
        IINC = ABS(NSTEP)
      ELSEIF (NCONF/100 == 1) THEN
        IMTS = NINT(REAL(NSTEP,JPRB)*TSTEP/60._JPRB)
        IINC = (IMTS/60)*100+MOD(IMTS,60)
      ELSEIF (IABS(NCONF)/100 == 8) THEN
        CLFGRA(10:10) = '-'
        IINC = NSTOP-NSTEP
      ELSE
        IINC = NSTEP
      ENDIF
      WRITE(CLFGRA(7:9),'(I3.3)') NSIM4D
      WRITE(CLFGRA(11:),'(I6.6)') IINC
      CLFNSH=CLFGRA

    ELSEIF(LTWBGV) THEN

      CLFBGV = CFNBGV
      WRITE(CLFBGV(7:),'(I3.3)') MBGVEC
      CLFNSH=CLFBGV

    ELSEIF(LTWCGL) THEN

      CLFCGL = CFNCGL
      WRITE(CLFCGL(7:),'(I3.3)') MCGLVEC
      CLFNSH=CLFCGL

    ELSEIF(LTWSKFY) THEN

      CLFSKF = CFNSKFY
      WRITE(CLFSKF(7:),'(I3.3)') MSKFVEC
      CLFNSH=CLFSKF

    ELSEIF(LTWSKFZ) THEN

      CLFSKF = CFNSKFZ
      WRITE(CLFSKF(7:),'(I3.3)') MSKFVEC
      CLFNSH=CLFSKF

    ELSE

      CLFNSH=' '
      CLFNSH(1:NLPATH+4) = CFNSH(1:NLPATH+4)
      IF (NSTEP < 0) THEN
        WRITE(CLFNSH(NLPATH+5:),'(I5.4)') NSTEP
      ELSE
        IF (LINC) THEN
          IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
        ELSE
          IINC = NSTEP
        ENDIF
        WRITE(CLFNSH(NLPATH+5:),'("+",I6.6)') IINC
      ENDIF
    ENDIF

    CALL PPOPEN(CLFNSH)

  ENDIF


! For each of the spectral fields contained in my processor, send them
! to the respective output processor

  ILEVLC = NUMLL(MYSETV)

  IF( NFLDOUT == 0 )THEN
    IFLDOUT = ISHMAX
  ELSE
    IFLDOUT = MIN(NFLDOUT,ISHMAX)
  ENDIF
  IF( NOUTTYPE == 1 )THEN
    IMUL=2
  ELSE
    IMUL=1 
  ENDIF
  IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN/(NSPEC2G*IMUL))*NSTROUT))
  IF( NPROC == 1 )THEN
    IFLDOUT = 1
  ENDIF

  DO JFLOOP=1,ISHMAX,IFLDOUT

    DO JF=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDOUT-1)
      IPARAM = IGRIBIOSH(1,JF)
      ILEVEL = IGRIBIOSH(2,JF)
      IBSET  = IGRIBIOSH(3,JF)
      ILOCLV = IGRIBIOSH(4,JF)
      IF( IBSET == MYSETV )THEN
        IF    ( IPARAM == NGRBZ )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPOR(J)
          ENDDO
        ELSEIF( IPARAM == NGRBT )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPT(ILOCLV,J)
          ENDDO
        ELSEIF( IPARAM == NGRBQ )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPQ(ILOCLV,J)
          ENDDO
        ELSEIF( IPARAM == NGRBO3 )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPO3(ILOCLV,J)
          ENDDO
        ELSEIF( IPARAM == NGRBVO )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPVOR(ILOCLV,J)
          ENDDO
        ELSEIF( IPARAM == NGRBLNSP )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPSP(J)
          ENDDO
        ELSEIF( IPARAM == NGRBD )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPDIV(ILOCLV,J)
          ENDDO
        ELSE
          WRITE(NULERR,'(A,I6)')' WRMLPPG: SH INVALID IPARAM ',IPARAM
          CALL ABOR1(' WRMLPPG: SH INVALID IPARAM ')
        ENDIF
        IF( NSPEC2 > 0 )THEN
          ISND = IGRIBIOSH(5,JF)
          ITAG = MTAGDISTSP
          IF( NPROC > 1 )THEN
            CALL MPL_SEND(ZFPDAT1(1:NSPEC2),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='WRMLPPG:')
          ENDIF
        ENDIF
      ENDIF
    ENDDO

! For those spectral fields my processor is assigned to output,
! gather the field from the required processors, and then output.

    DO JF=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDOUT-1)
      IF( IGRIBIOSH(5,JF) == MYPROC )THEN
        IPARAM = IGRIBIOSH(1,JF)
        ILEVEL = IGRIBIOSH(2,JF)
        IBSET  = IGRIBIOSH(3,JF)
        IPARAMO=IPARAM
        ILEVELO=ILEVEL

! In case of 2-D model, LNSP contains Z and is output'ed as
! Z, model level 2
        IF(NFLEVG == 1.AND.IPARAM == NGRBLNSP)THEN
          IPARAM=NGRBZ
          ILEVEL=2
        ENDIF

!      Receive spectral field

        DO JA=1,NPRTRW
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)
          IF( ILEN > 0 )THEN
            CALL SET2PE(IRCV,0,0,JA,IBSET)
            ITAG = MTAGDISTSP
            IF( NPROC > 1 )THEN
              CALL MPL_RECV(ZFPDAT1(NPOSSP(JA):NPOSSP(JA+1)-1), &
               & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPG:')
            ENDIF
          ENDIF
        ENDDO

!     Reorder spectral field into required grib format

        DO J=1,NSPEC2G
          ZFPDAT(J) = _ZERO_
        ENDDO
        II = 0
        DO JM=0,NSMAX
          IPROCA = NPROCM(JM)
          DO JN=JM,NSMAX
            ISP = NDIM0G(JM)+(JN-JM)*2
            ZFPDAT(II+1) = ZFPDAT1(ISP)
            ISP = ISP+1
            IF(JM /= 0) THEN
              ZFPDAT(II+2) = ZFPDAT1(ISP)
            ELSE
              ZFPDAT(II+2) = _ZERO_
            ENDIF
            II = II+2
          ENDDO
        ENDDO

!      Write out field

        CALL MODNSEC(IPARAM,ILEVEL,'SH','ML',ZFPDAT)
        CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
         &ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
        IF (IERR > 0) THEN
          WRITE(NULERR,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRMLPPG (GRIBEX) ')
        ENDIF
        IF( NOUTTYPE == 2 )THEN
          WRITE(CLPAR,'(I3.3)') NSEC1(6)
          ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
          WRITE(CLEVEL,'(I4.4)') NSEC1(8)
          ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
          ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
          IF(ISTAT /= 0) THEN
            WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
            CALL ABOR1('WRMLPPG: WRITEFDB')
          ENDIF
        ELSE
          CALL PPBUFFER(CLFNSH,IGRIB,IWORD)
        ENDIF
      ENDIF
      IRCV=IGRIBIOSH(5,JF)
      ITAG = MTAGDISTSP+1
      IF( NOUTTYPE == 1 .AND. IRCV /= 1 )THEN
        IF( MYPROC == 1 )THEN
          CALL MPL_RECV(IWORD, &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL MPL_RECV(IGRIB(1:IWORD), &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL PPBUFFER(CLFNSH,IGRIB,IWORD)
        ELSEIF( MYPROC == IRCV )THEN
          ISND=1
          CALL MPL_SEND(IWORD, &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL MPL_SEND(IGRIB(1:IWORD), &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPG:')
        ENDIF
      ENDIF
    ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='WRMLPPG:')
    ENDIF
  ENDDO

ENDIF

!*       2.7   CODE AND WRITE OUT TIDAL FILE (IN PSEUDO-GRIB)

IGRIBCD = NGRBAT
IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN

!*       2.7.1   MESSAGE PASSING VERSION : GATHER TIDAL WAVE CONTRIBUTIONS ON
!                ONE PE. THIS PE WILL WRITE OUT THE COMPLETE TIDAL FILE

  IF (LNMIRQ.AND.LEXTIDE.AND.NPROC > 1) THEN
    CALL COMTIDE(TIDE,-1)
  ENDIF
  LLWRITETIDAL=(NPROCM(1) == MYSETW.AND.NVMODIST(1,MYSETV) == 1)
  IF(LNMIRQ.AND.LEXTIDE.AND.LLWRITETIDAL) THEN

    CLBL0 = 'TIDE'

    IBLO1(1) = 98
    IBLO1(2) = 255
    IBLO1(3) = 255
    IBLO1(4) = 0
    IBLO1(5) = IGRIBCD
    IBLO1(6) = 255
    IBLO1(7) = 255
    IBLO1(8) = 255
    IYEARTD  = MOD(NCCAA(NINDAT),100)
    IMONTHTD = NMM(NINDAT)
    IDAYTD   = NDD(NINDAT)
    IHOURTD  = NCTH(NSSSSS+600)
    IBLO1(9) = IYEARTD
    IBLO1(10)= IMONTHTD
    IBLO1(11)= IDAYTD
    IBLO1(12)= IHOURTD
    IBLO1(13)= 0
    IBLO1(14)= 1
    IBLO1(15)= 0
    IBLO1(16)= 0
    IBLO1(17)= 0
    IBLO1(18)= 0

    DO J=1,30
      IDDR(J)=0
    ENDDO
    IDDR(1)  = 30
    IDDR(2)  = 30
!     "IFS" tidal file indicator:
    IDDR(3)  = 1994
    IDDR(9)  = IHOURTD*10000
    IDDR(10) = NAMD(NINDAT)
    IDDR(11) = IDDR(9)
    IDDR(12) = IDDR(10)
    IDDR(15) = 1
    IDDR(16) = 1
    IDDR(17) = 30
    IDDR(19) = NVMODT
    IDDR(20) = 2*(NTIDL+1)
    IDDR(21) = NTIDMAX
    IDDR(18) = 4*IDDR(19)*IDDR(20)*IDDR(21)

    ILENCH = 0
    ILENLO = 0
    ILENIN = 30
    ILENRE = NVMODT*8*(NTIDL+1)*(4*NTIDMAX-1)

    IBYTE  = 3
    IBIT   = NINTLEN*8
    IROUND = 1
    IDIM   = 2*NSPEC2G
    IRSERV = 120
    CALL CODEPS(CLBL0,CLDATA,ILENCH,TIDE(1,1,2),ILENRE,IDDR,&
     &ILENIN,IBYTE,LLDAT,ILENLO,IBLO1,IGRIB,IDIM,&
     &IRSERV,IBIT,IWORD,IROUND,IERR)
    IF(NOUTTYPE == 2) THEN
      WRITE(CLPAR,'(I3.3)') IBLO1(5)
      ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
      WRITE(CLEVEL,'(I4.4)') 1
      ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
      ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
      IF(ISTAT /= 0) THEN
        WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
        CALL ABOR1('WRMLPPG 2.7')
      ENDIF
    ENDIF
  ELSE
    WRITE(NULOUT,'(A)')' P.P. OF TIDAL FIELD REQUESTED BUT NOT AVAILABLE !!!'
  ENDIF
ENDIF

!      -----------------------------------------------------------

LLWRSURF = .NOT.(LTWBGV.OR.LTWCGL.OR.LTWSKFY.OR.LTWSKFZ) .AND.&
     &(LRSUP.AND.(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.&
      &NCONF == 151.OR.NCONF == 131.OR.NCONF == 101)

ALLOCATE (ZGP(NPROMA,MAX(NGP,NFGPUA)))

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

IF ( LLWRSURF ) THEN

  IF(NOUTTYPE == 2) THEN
    ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
    ISTAT = ISETVALFDB(NFDBREF,'levt','s')
  ENDIF


!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT = 1
  IPTS = NGPTOT
  ILPT = NGPTOT

  INUMFLD = NMAXGCOD
  IPT     = 0
  IGGMAX=0
  DO JCODE=1,NO2DGG
    ICODE = M2DGGP(JCODE)
    IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,ICODE)
    IF(IPOS <= INUMFLD) THEN
      IPT = IPT+1
      IFLDPT(IPT) = NFLDPTP(IPOS)
      IFLDGB(IPT) = ICODE
      IGGMAX = IGGMAX+1
      IGRIBIOGG(1,IGGMAX) = ICODE
    ELSE
      IF(ICODE /= NGRBZ) THEN
        WRITE(NULOUT,'(A,I4,A)') ' WRMLPP - GRIB CODE ',ICODE,' NOT FOUND '
      ELSE
      ENDIF
    ENDIF
  ENDDO
  ICODE = NGRBZ
  IFOUND  = ISRCHEQ(NO2DGG,M2DGGP,1,ICODE)
  IF(IFOUND <= NO2DGG) THEN
    IGGMAX = IGGMAX+1
    IGRIBIOGG(1,IGGMAX) = ICODE
  ENDIF


! Now determine which nodes will be responsible for performing output
! using a simple modulo function

  DO J=1,IGGMAX
    II = IGRIBIOGG(1,J)
! Force max and min 2m T to processor 1 to get gribheader right
    IF(II == NGRBMX2T .OR. II == NGRBMN2T) THEN
      IGRIBIOGG(2,J) = 1
    ELSE
      IGRIBIOGG(2,J) = MOD(J-1,NSTROUT)+1
    ENDIF
  ENDDO

  IF(NOUTTYPE /= 2.AND. IGGMAX > 0 ) THEN
    CLFNGG = ' '
    CLR1 = CFNGG(1:5)
    CLR2 = CFNGG(6:9)
    IF (LINC) THEN
      IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
    ELSE
      IINC = NSTEP
    ENDIF
    IF (NSTEP < 0) THEN
      WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
    ELSE
      WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
    ENDIF
    CALL PPOPEN(CLFNGG)
  ENDIF

  IF( NFLDOUT == 0 )THEN
    IFLDOUT = IGGMAX
  ELSE
    IFLDOUT = MIN(NFLDOUT,IGGMAX)
  ENDIF
  IF( NOUTTYPE == 1 )THEN
    IMUL=2
  ELSE
    IMUL=1 
  ENDIF
  IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN/(NGPTOTG*IMUL))*NSTROUT))
  IF( NPROC == 1 )THEN
    IFLDOUT = 1
  ENDIF

  IFIELDST = IPT

  DO JFLOOP=1,IGGMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

    DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)
      IGRIBCD = IGRIBIOGG(1,JF)
      IF( IGRIBCD == NGRBZ )THEN
        DO JROF=1,NGPTOT
          ZREAL(JROF) = OROG(JROF)
        ENDDO
      ELSE
        II=0
        IPCT=1
        DO JSTGLO=1,NGPTOT,NPROMA
          IST=1
          IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IF( GPPBUF%IPACK == 1 )THEN
            DO J=JSTGLO,JSTGLO+IEND-IST
              ZREAL(J)=GPPBUF%GPBUF(II*NPROMA+(IFLDPT(JF)-1)*IEND+J-JSTGLO+1)
            ENDDO
            II=II+GPPBUF%IFIELDS
          ELSE
            CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)
            DO J=JSTGLO,JSTGLO+IEND-IST
              ZREAL(J)=ZGP(J-JSTGLO+1,IFLDPT(JF))
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

      ZD1 = RDAW(1)
      ZD2 = RDAW(2)
      ZD3 = RDAW(3)
      ZD4 = RDAW(4)
      IF = JF
      IF    (IFLDGB(IF) == NGRBSWL1 ) THEN
        ZSCALE = _ONE_/(RHOH2O*ZD1)
      ELSEIF(IFLDGB(IF) == NGRBSD  ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBLSP ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBCP  ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBSF  ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBSWL2) THEN
        ZSCALE = _ONE_/(RHOH2O*ZD2)
      ELSEIF(IFLDGB(IF) == NGRBSR  ) THEN
        ZSCALE = _ONE_/RG
      ELSEIF(IFLDGB(IF) == NGRBE   ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBSWL3) THEN
        ZSCALE = _ONE_/(RHOH2O*ZD3)
      ELSEIF(IFLDGB(IF) == NGRBSRC ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBRO  ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBSWL4) THEN
        ZSCALE = _ONE_/(RHOH2O*ZD4)
      ELSEIF(IFLDGB(IF) == NGRBCSF ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBLSF ) THEN
        ZSCALE = _ONE_/RHOH2O
      ELSEIF(IFLDGB(IF) == NGRBFSR ) THEN
        ZSCALE = _ONE_/RG
      ELSEIF(IFLDGB(IF) == NGRBSDOR) THEN
        ZSCALE = _ONE_/RG
      ELSE
        ZSCALE = _ONE_
      ENDIF
      IF(ZSCALE /= _ONE_) THEN
        DO J=IFPT,ILPT
          ZREAL(J) = ZREAL(J)*ZSCALE
        ENDDO
      ENDIF

      CALL OSNDGPF(ZREAL,IGRIBCD,0,IGRIBIOGG(2,JF))

    ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

    DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)

      IF( IGRIBIOGG(2,JF) == MYPROC )THEN

        IGRIBCD = IGRIBIOGG(1,JF)

        CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,0)

!*       4.3   WRITE SURFACE FIELDS

        CALL MODNSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
        CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,&
         &ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

        IF (IERR > 0) THEN
          WRITE(NULERR,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRMLPPG (GRIBEX) ')
        ENDIF

        IF(NOUTTYPE == 2) THEN
          WRITE(CLPAR,'(I3.3)') NSEC1(6)
          ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
          WRITE(CLEVEL,'(I4.4)') 0
          ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
          ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
          IF(ISTAT /= 0) THEN
            WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
            CALL ABOR1('WRMLPPG 4.3')
          ENDIF
        ELSE
          CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
        ENDIF
      ENDIF
      IRCV=IGRIBIOGG(2,JF)
      ITAG = MTAGDISTGP+1
      IF( NOUTTYPE == 1 .AND. IRCV /= 1 )THEN
        IF( MYPROC == 1 )THEN
          CALL MPL_RECV(IWORD, &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL MPL_RECV(IGRIG(1:IWORD), &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
        ELSEIF( MYPROC == IRCV )THEN
          ISND=1
          CALL MPL_SEND(IWORD, &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL MPL_SEND(IGRIG(1:IWORD), &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPG:')
        ENDIF
      ENDIF

    ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='WRMLPPG:')
    ENDIF

  ENDDO

ENDIF


!      -----------------------------------------------------------

!*       5.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

IF (LGPUA) THEN
  IF(NOUTTYPE == 2) THEN
    ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
    ISTAT = ISETVALFDB(NFDBREF,'levt','m')
  ENDIF


!*       5.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT = 1
  IPTS = NGPTOT
  ILPT = NGPTOT

  IPTQ  = -99999
  IPTO3 = -99999
  IPTL  = -99999
  IPTI  = -99999
  IPTA  = -99999
  IPT = 1
  IF (LGPQ) THEN
    IPTQ = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IF (LGPO3) THEN
    IPTO3 = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IF (LGPL) THEN
    IPTL = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IF (LGPI) THEN
    IPTI = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  IF (LGPA) THEN
    IPTA = IPT
    IPT  = IPT+NFLEVG
  ENDIF
  ICOUNT = 0
  DO JCODE=1,NO3DGGM
    ICODE = M3DGGM(JCODE)
    IF    (ICODE == NGRBQ   ) THEN
      IPT = IPTQ-1
    ELSEIF(ICODE == NGRBO3 ) THEN
      IPT = IPTO3-1
    ELSEIF(ICODE == NGRBCLWC) THEN
      IPT = IPTL-1
      ZSCALE=RLMIN
    ELSEIF(ICODE == NGRBCIWC) THEN
      IPT = IPTI-1
      ZSCALE=RLMIN
    ELSEIF(ICODE == NGRBCC  ) THEN
      IPT = IPTA-1
      ZSCALE=RAMIN
    ELSE
      WRITE(NULERR,'('' WRMLPPG - GRIB CODE UNKNOWN '')')
      WRITE(NULERR,'('' GRIB CODE = '',I3.3)') ICODE
      CALL ABOR1('WRMLPPG: ABOR1 CALLED')
    ENDIF
    DO JLEV=1,NFLEVG
      ICOUNT = ICOUNT+1
      IPT    = IPT+1
      IFLDPTU(ICOUNT) = IPT
      IGRIBU (ICOUNT) = ICODE
      ILEVELU(ICOUNT) = JLEV
    ENDDO
  ENDDO

  IFIELDST = ICOUNT
  IJUMP    = MIN(NGPTOT,NPROMA)


! Now determine which nodes will be responsible for performing output
! using a simple modulo function
  DO J=1,IFIELDST
    ISENDU(J)=MOD(J-1,NSTROUT)+1
  ENDDO

  IF(NOUTTYPE /= 2.AND. IFIELDST > 0 ) THEN
    CLFNGG = ' '
    CLR1 = CFNGG(1:5)
    CLR2 = CFNGG(6:9)
    IF (LINC) THEN
      IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
    ELSE
      IINC = NSTEP
    ENDIF
    IF (NSTEP < 0) THEN
      WRITE(CLFNGG,'(A5,A4,I5.4)')CLR1,CLR2,NSTEP
    ELSE
      WRITE(CLFNGG,'(A5,A4,''+'',I6.6)')CLR1,CLR2,IINC
    ENDIF
    CALL PPOPEN(CLFNGG)
  ENDIF

  IF( NFLDOUT == 0 )THEN
    IFLDOUT=IFIELDST
  ELSE
    IFLDOUT=MIN(NFLDOUT,IFIELDST)
  ENDIF
  IF( NOUTTYPE == 1 )THEN
    IMUL=2
  ELSE
    IMUL=1 
  ENDIF
  IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN/(NGPTOTG*IMUL))*NSTROUT))
  IF( NPROC == 1 )THEN
    IFLDOUT=1
  ENDIF

  DO JFLOOP=1,IFIELDST,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

    DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)
      IGRIBCD = IGRIBU(JF)
      ILEVEL  = ILEVELU(JF)
      II=0
      IPCT=1
      DO JSTGLO=1,NGPTOT,NPROMA
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IF( GPUABUF%IPACK == 1 )THEN
          DO J=JSTGLO,JSTGLO+IEND-IST
            ZREAL(J)=GPUABUF%GPBUF(II*NPROMA+(IFLDPTU(JF)-1)*IEND+J-JSTGLO+1)
          ENDDO
          II=II+GPUABUF%IFIELDS
        ELSE
          CALL SC2RDG(GPUABUF,IPCT,JSTGLO,IST,IEND,ZGP)
          DO J=JSTGLO,JSTGLO+IEND-IST
            ZREAL(J) = ZGP(J-JSTGLO+1,IFLDPTU(JF))
          ENDDO
        ENDIF
      ENDDO

      CALL OSNDGPF(ZREAL,IGRIBCD,ILEVEL,ISENDU(JF))

    ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

    DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)

      IF( ISENDU(JF) == MYPROC )THEN

        IGRIBCD = IGRIBU (JF)
        ILEVEL  = ILEVELU(JF)

        CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,ILEVEL)

        IF(IGRIBCD == NGRBCC.OR.&
         &IGRIBCD == NGRBCLWC.OR.&
         &IGRIBCD == NGRBCIWC) THEN
!                 prevent small values falling outside physical range
          ZZSCALE=_ONE_/ZSCALE
          DO JL=1,NGPTOTG
            IZZ=ZBUF(JL)*ZZSCALE
            ZBUF(JL)=IZZ*ZSCALE
          ENDDO
        ENDIF

!*       5.3   WRITE FIELDS

        CALL MODNSEC(IGRIBCD,ILEVEL,'GG','ML',ZFPDAT)

        CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,&
         &ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

        IF (IERR > 0) THEN
          WRITE(NULERR,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRMLPPG (GRIBEX 2) ')
        ENDIF
        IF(NOUTTYPE == 2) THEN
          WRITE(CLPAR,'(I3.3)') NSEC1(6)
          ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
          WRITE(CLEVEL,'(I4.4)') ILEVEL
          ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
          ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
          IF(ISTAT /= 0) THEN
            WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
            CALL ABOR1('WRMLPPG 5.3')
          ENDIF
        ELSE
          CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
        ENDIF
      ENDIF
      IRCV=ISENDU(JF)
      ITAG = MTAGDISTGP+1
      IF( NOUTTYPE == 1 .AND. IRCV /= 1 )THEN
        IF( MYPROC == 1 )THEN
          CALL MPL_RECV(IWORD, &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL MPL_RECV(IGRIG(1:IWORD), &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
        ELSEIF( MYPROC == IRCV )THEN
          ISND=1
          CALL MPL_SEND(IWORD, &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPG:')
          CALL MPL_SEND(IGRIG(1:IWORD), &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPG:')
        ENDIF
      ENDIF

    ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='WRMLPPG:')
    ENDIF

  ENDDO

ENDIF

IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)

!     ---------------------------------------------------------------

RETURN
END SUBROUTINE WRMLPPG
