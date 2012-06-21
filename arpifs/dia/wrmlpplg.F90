SUBROUTINE WRMLPPLG(CDCONF)

!**** *WRMLPPLG*  - writes out some model level fields in GRIB

!     Purpose.
!     --------
!     Write out model level fields in lagged mode, after going
!     into grid-point space and calling the physics.

!**   Interface.
!     ----------
!        *CALL* *WRMLPPLG(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  
!     ----------

!         GRIBEX   - GRIB coding
!         WRBUDG   - write out "budget record"
!         MODNSEC  - modify GRIB headers


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        MARS users guide

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-25 (From WRMLPPL)
!       Modified : 94-04-26 M.Hamrud (introduction of MODNSEC)
!       Modified : 94-06-13 C.Temperton (spectral RT option)
!       Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!       Modified : 95-10-20 M.Hamrud (Interface block for EXTGPF)
!       Modified : 95-10-20 M.Hamrud (Merge with DM version)
!       Modified : 96-10-09 F. Rabier (add timestep in PP of increments)
!       Modified : 97-10-14 G. Mozdzynski (support mpi-io)
!    R. El Khatib : 99-12-28 remove poles rows
!       Modified : 00-09-01 D.Dent: convert from MPE to MPL
!       Modified : 00-12-21 G.Mozdzynski: perform grib encoding in
!                                         parallel for NOUTTYPE=1
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NSTROUT  ,&
            &NFLDOUT  ,NOUTTYPE ,NPROCM   ,NUMLL    ,NPTRLL   ,&
            &NBSETLEV ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMTAG   , ONLY : MTAGDISTSP ,MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NSTOP    ,NPROC    ,&
            &NPRTRW   ,LSPRT    ,LOBSC1   ,&
            &NSTEPINI
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,&
            &NSMAX    ,NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D    ,&
            &NDGSA
USE YOMDPHY  , ONLY : NGP
USE YOMSP    , ONLY : SPAUX
USE YOMDYN   , ONLY : TSTEP
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNRF    ,CFNAN    ,&
            &CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,CFNCGL   ,&
            &LINC     ,NFDBREF  ,NLPATH
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,&
            &LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,&
            &LTWCGL
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NLOCGRB  ,&
            &NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBBV   ,&
            &NGRBT    ,NGRBW    ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,&
            &NGRBCP   ,NGRBSF   ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,&
            &NGRBE    ,NGRBSWL3 ,NGRBSRC  ,NGRBRO   ,NGRBSWL4 ,&
            &NGRBCSF  ,NGRBLSF  ,NGRBFSR
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMPPC   , ONLY : M3DSPM   ,M2DGGPL  ,MGGLEV   ,M3DGGEX  ,&
            &NO2DGG   ,NO3DSPM  ,NO2DGGL  ,NOGGLEV  ,NO3DGGEX ,&
            &LRSUP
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
CHARACTER CLFNGG*30
CHARACTER CLFGRA*30
CHARACTER CLFINC*30
CHARACTER CLPAR*3,CLEVEL*4
REAL_B :: ZFPDAT(NSPEC2G)
REAL_B :: ZFPDAT1(NSPEC2G)
REAL_B :: ZREAL(NGPTOTG)
REAL_B :: ZBUF (NGPTOTG)
REAL_B, ALLOCATABLE :: ZGP(:,:)
INTEGER_M :: IGRIB(NSPEC2G),IGRIG(NGPTOTG)
INTEGER_M :: IFLDPT(NGP)
INTEGER_M :: IFLDGB(NGP),IFLDLV(NGP)
INTEGER_M :: IGRIBIOGG(2,NO2DGG+1)
INTEGER_M :: IGRIBIOEX(2,NGP)
INTEGER_M :: IGRIBIOSH(5,NS3D*NFLEVG+NS2D)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, IBSET, ICODE, ID1, IDAY, IDD, IEF, IEND,&
             &IERR, IEXMAX, IF, IFLDOUT, IFPT, IGGMAX, &
             &IGRIBCD, IHOUR, IHOUR1, IHOURS, II, IINC, &
             &IJUMP, ILEN, ILENF, ILENG, ILEV, ILEVEL, &
             &ILEVLC, ILOCLV, ILPT, IM1, IMIN, IMM, IMTS, &
             &INF, INUMFLD, IPARAM, IPCT, IPOS, IPROCA, &
             &IPT, IPTS, IRCV, ISEC, ISHMAX, ISND, &
             &ISP, IST, ISTAT, ITAG, IWORD, IYYMMD, &
             &IYYYY, IYYYY1, J, JA, JCODE, JF, JFLOOP, &
             &JGL, JLEV, JM, JN, JSTGLO, IMUL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLZGP

!     LOCAL REAL SCALARS
REAL_B :: ZD1, ZD2, ZD3, ZD4, ZSCALE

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

!     VERTICAL VORTICITY.

  IGRIBCD = NGRBW
  IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
  ENDIF

!     TEMPERATURE

  IGRIBCD = NGRBT
  IF(LSPRT.AND.ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD) <= NO3DSPM) THEN
    DO JLEV=1,NFLEVG
      ISHMAX = ISHMAX+1
      IGRIBIOSH(1,ISHMAX) = IGRIBCD
      IGRIBIOSH(2,ISHMAX) = JLEV
      IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
      IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
    ENDDO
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
        IF    ( IPARAM == NGRBW )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPAUX(ILOCLV,J,1)
          ENDDO
        ELSEIF( IPARAM == NGRBT )THEN
          DO J=1,NSPEC2
            ZFPDAT1(J) = SPAUX(ILOCLV,J,2)
          ENDDO
        ELSE
          CALL ABOR1(' WRMLPPLG: SH INVALID IPARAM ')
        ENDIF
        IF( NSPEC2 > 0 )THEN
          ISND = IGRIBIOSH(5,JF)
          ITAG = MTAGDISTSP
          IF( NPROC > 1 )THEN
            CALL MPL_SEND(ZFPDAT1(1:NSPEC2),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='WRMLPPLG:')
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

!      Receive spectral field

        DO JA=1,NPRTRW
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)
          IF( ILEN > 0 )THEN
            CALL SET2PE(IRCV,0,0,JA,IBSET)
            ITAG = MTAGDISTSP
            IF( NPROC > 1 )THEN
              CALL MPL_RECV(ZFPDAT1(NPOSSP(JA):NPOSSP(JA+1)-1), &
               & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPLG:')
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
          WRITE(NULOUT,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRMLPPLG (GRIBEX) ')
        ENDIF
        IF( NOUTTYPE == 2 )THEN
          WRITE(CLPAR,'(I3.3)') NSEC1(6)
          ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
          WRITE(CLEVEL,'(I4.4)') NSEC1(8)
          ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
          ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
          IF(ISTAT /= 0) THEN
            WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
            CALL ABOR1('WRMLPPLG: WRITEFDB')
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
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPLG:')
          CALL MPL_RECV(IGRIB(1:IWORD), &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPLG:')
          CALL PPBUFFER(CLFNSH,IGRIB,IWORD)
        ELSEIF( MYPROC == IRCV )THEN
          ISND=1
          CALL MPL_SEND(IWORD, &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPLG:')
          CALL MPL_SEND(IGRIB(1:IWORD), &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPLG:')
        ENDIF
      ENDIF

    ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='WRMLPPLG:')
    ENDIF
  ENDDO

ENDIF


!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

IF ( .NOT.(LTWBGV.OR.LTWCGL) .AND.&
     &(LRSUP.AND.(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.&
      &NCONF == 151.OR.NCONF == 131.OR.NCONF == 101) ) THEN

  LLZGP = GPPBUF%IPACK /= 1
  IF (LLZGP) THEN
    ALLOCATE(ZGP(NPROMA,NGP))
  ENDIF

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
  DO JCODE=1,NO2DGGL
    ICODE = M2DGGPL(JCODE)
    IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,ICODE)
    IF(IPOS <= INUMFLD) THEN
      IPT = IPT+1
      IFLDPT(IPT) = NFLDPTP(IPOS)
      IFLDGB(IPT) = ICODE
      IGGMAX = IGGMAX+1
      IGRIBIOGG(1,IGGMAX) = ICODE
    ELSE
      IF(ICODE /= NGRBBV) THEN
        WRITE(NULOUT,'(A,I4,A)') ' WRMLPPLG - GRIB CODE ',ICODE,' NOT FOUND '
      ENDIF
    ENDIF
  ENDDO


! Now determine which nodes will be responsible for performing output
! using a simple modulo function

  DO J=1,IGGMAX
    IGRIBIOGG(2,J) = MOD(J-1,NSTROUT)+1
  ENDDO

  IJUMP = MIN(NGPTOT,NPROMA)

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


  DO JFLOOP=1,IGGMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

    DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)
      IGRIBCD = IGRIBIOGG(1,JF)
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


!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

      ZD1 = 0.07_JPRB
      ZD2 = 0.21_JPRB
      ZD3 = 0.72_JPRB
      ZD4 = 1.89_JPRB
      IF = JF
      IF    (IFLDGB(IF) == NGRBSWL1 ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBSD  ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBLSP ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBCP  ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBSF  ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBSWL2) THEN
        ZSCALE = 1.0E-3_JPRB*ZD1/ZD2
      ELSEIF(IFLDGB(IF) == NGRBSR  ) THEN
        ZSCALE = _ONE_/RG
      ELSEIF(IFLDGB(IF) == NGRBE   ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBSWL3) THEN
        ZSCALE = 1.0E-3_JPRB*ZD1/ZD3
      ELSEIF(IFLDGB(IF) == NGRBSRC ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBRO  ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBSWL4) THEN
        ZSCALE = 1.0E-3_JPRB*ZD1/ZD4
      ELSEIF(IFLDGB(IF) == NGRBCSF ) THEN
        ZSCALE = 1.0E-3_JPRB
      ELSEIF(IFLDGB(IF) == NGRBLSF ) THEN
        ZSCALE = 1.0E-3_JPRB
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
          WRITE(NULOUT,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRMLPPLG (GRIBEX) ')
        ENDIF
        IF(NOUTTYPE == 2) THEN
          WRITE(CLPAR,'(I3.3)') NSEC1(6)
          ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
          WRITE(CLEVEL,'(I4.4)') 0
          ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
          ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
          IF(ISTAT /= 0) THEN
            WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
            CALL ABOR1('WRMLPPLG 4.3')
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
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPLG:')
          CALL MPL_RECV(IGRIG(1:IWORD), &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPLG:')
          CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
        ELSEIF( MYPROC == IRCV )THEN
          ISND=1
          CALL MPL_SEND(IWORD, &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPLG:')
          CALL MPL_SEND(IGRIG(1:IWORD), &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPLG:')
        ENDIF
      ENDIF

    ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='WRMLPPLG:')
    ENDIF

  ENDDO



!*       4.4   WRITE OUT BUDGET RECORD
  IF(ISRCHEQ(NO2DGGL,M2DGGPL,1,128) <= NO2DGGL) THEN
    CALL WRBUDG
  ENDIF



!*       4.5   COPY FROM NPROMA FORMAT TO FIELD FORMAT


  IF(NO3DGGEX > 0) THEN
    IF(NOUTTYPE == 2) THEN
      ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
      ISTAT = ISETVALFDB(NFDBREF,'levt','m')
    ENDIF
    INUMFLD = NMAXGCOD
    IPT     = 0
    IEXMAX=0
    DO JCODE=1,NO3DGGEX
      ICODE = M3DGGEX(JCODE)
      IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,ICODE)
      IF(IPOS <= INUMFLD) THEN
        DO JLEV=1,NOGGLEV
          ILEV = MGGLEV(JLEV)
          IPT = IPT+1
          IFLDPT(IPT) = NFLDPTP(IPOS)+ILEV-1
          IFLDGB(IPT) = ICODE
          IFLDLV(IPT) = ILEV
          IEXMAX = IEXMAX+1
          IGRIBIOEX(1,IEXMAX) = ICODE
        ENDDO
      ELSE
        WRITE(NULOUT,'(A,I4,A)') ' WRMLPPLG - GRIB CODE ',ICODE,' NOT FOUND '
      ENDIF
    ENDDO


! Now determine which nodes will be responsible for performing output
! using a simple modulo function

    DO J=1,IEXMAX
      IGRIBIOEX(2,J) = MOD(J-1,NSTROUT)+1
    ENDDO

    IJUMP = MIN(NGPTOT,NPROMA)

    IF(NOUTTYPE /= 2.AND. IEXMAX > 0 ) THEN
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
      IFLDOUT = IEXMAX
    ELSE
      IFLDOUT = MIN(NFLDOUT,IEXMAX)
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


    DO JFLOOP=1,IEXMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

      DO JF=JFLOOP,MIN(IEXMAX,JFLOOP+IFLDOUT-1)
        IGRIBCD = IGRIBIOEX(1,JF)
        ILEV    = IFLDLV(JF)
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

        CALL OSNDGPF(ZREAL,IGRIBCD,ILEV,IGRIBIOEX(2,JF))

      ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

      DO JF=JFLOOP,MIN(IEXMAX,JFLOOP+IFLDOUT-1)

        IF( IGRIBIOEX(2,JF) == MYPROC )THEN

          IGRIBCD = IGRIBIOEX(1,JF)
          ILEV    = IFLDLV(JF)

          CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,ILEV)

!*       4.6   WRITE "UPPER AIR" GRID-POINT FIELDS

          CALL MODNSEC(IGRIBCD,ILEV,'GG','ML',ZFPDAT)
          CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,&
           &ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

          IF (IERR > 0) THEN
            WRITE(NULOUT,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
            CALL ABOR1(' PB IN WRMLPPLG (GRIBEX) ')
          ENDIF
          IF(NOUTTYPE == 2) THEN
            WRITE(CLPAR,'(I3.3)') NSEC1(6)
            ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
            WRITE(CLEVEL,'(I4.4)') NSEC1(8)
            ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
            ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
            IF(ISTAT /= 0) THEN
              WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
              CALL ABOR1('WRMLPPLG 4.6')
            ENDIF
          ELSE
            CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
          ENDIF
        ENDIF

        IRCV=IGRIBIOEX(2,JF)
        ITAG = MTAGDISTGP+1
        IF( NOUTTYPE == 1 .AND. IRCV /= 1 )THEN
          IF( MYPROC == 1 )THEN
            CALL MPL_RECV(IWORD, &
             & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPLG:')
            CALL MPL_RECV(IGRIG(1:IWORD), &
             & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRMLPPLG:')
            CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
          ELSEIF( MYPROC == IRCV )THEN
            ISND=1
            CALL MPL_SEND(IWORD, &
             & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPLG:')
            CALL MPL_SEND(IGRIG(1:IWORD), &
             & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRMLPPLG:')
          ENDIF
        ENDIF

      ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='WRMLPPLG:')
      ENDIF

    ENDDO

  ENDIF
  IF (LLZGP) THEN
    IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)
  ENDIF

ENDIF



!      -----------------------------------------------------------

RETURN
END SUBROUTINE WRMLPPLG
