SUBROUTINE WRPLPPG(CDCONF)

!**** *WRPLPPG*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS
!                  IN GRIB

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT, EITHER TO THE FDB OR TO A
!     FILE, THE PRESSURE LEVEL POST-PROCESSED FIELDS.

!**   INTERFACE.
!     ----------
!        *CALL* *WRPLPPG(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - CONFIGURATION OF CALL
!        --------------------


!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-06-20 (From WRPLPP)
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-10-20 M.Hamrud - Interface block for EXTGPF
!        Modified : 95-10-20 M.Hamrud (Merge with DM version)
!        Modified : 97-10-14 G.Mozdzynski (support mpi-io)
!        Modified : 99-05-07 D.Dent       (remove scaling for relative humidity)
!    R. El Khatib : 99-12-28 remove poles rows
!        Modified : 00-02-16 T.Stockdale  (seasonal stream in fdb)
!        Modified : 00-09-01 D.Dent: convert from MPE to MPL
!        Modified : 00-12-21 G.Mozdzynski: perform grib encoding in
!                                          parallel for NOUTTYPE=1
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NSTROUT  ,&
            &NFLDOUT  ,NOUTTYPE ,NPROCM   ,NUMLL    ,NPTRLL   ,&
            &NBSETLEV ,NBSETSP  ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMTAG   , ONLY : MTAGDISTSP ,MTAGDISTGP
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NPROC    ,NPRTRW   ,&
            &NSTEPINI ,LOBSC1
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NPROMA   ,&
            &NFGPUA   ,NG2D1    ,NSMAX    ,NSPEC2G  ,NSPEC2   ,&
            &LGPUA    ,LGPQ     ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LGPO3    ,NFPAUXB
USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMDYN   , ONLY : TSTEP
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPP ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NTOTENS  ,&
            &NENSFNB  ,NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBW    ,&
            &NGRBVO   ,NGRBD    ,NGRBR    ,NGRBCLWC ,NGRBCIWC ,&
            &NGRBCC   ,NGRBO3
USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNPL    ,LINC     ,&
            &NFDBREF  ,NLPATH
USE YOMPPC   , ONLY : M3DSPP   ,M3DGGP   ,NO3DSP   ,NOPLEV   ,NO3DGGP  ,LMSLP
USE YOMPPW   , ONLY : NG3D1P
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMCST   , ONLY : RDAY
USE MPL_MODULE


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISETVALFDB
INTEGER_M, EXTERNAL :: IWRITEFDB


CHARACTER*1 CDCONF
CHARACTER CLFNSH*210
CHARACTER CLFNGG*30,CLR1*5,CLR2*4
CHARACTER CLPAR*3,CLEVEL*4
REAL_B :: ZFPDAT(NSPEC2G)
REAL_B :: ZFPDAT1(NSPEC2G)
REAL_B :: ZREAL(NDLON*NDGL)
REAL_B :: ZBUF (NDLON*NDGL)
INTEGER_M :: IGRIB(NSPEC2G),IGRIG(NDLON*NDGL)
INTEGER_M :: IFLDPTU(NFGPUA),IGRIBU(NFGPUA),ILEVELU(NFGPUA)
INTEGER_M :: ISENDU(NFGPUA)
INTEGER_M :: IGRIBIOSH(5,NG3D1P*NFLEVG+NG2D1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBF, IBSET, ICODE, ICOUNT, ID1, IDAY, IDD,&
             &IEF, IEND, IERR, IFIELDST, IFLDOUT, IFPT, &
             &IGRIBCD, IHOUR, IHOUR1, IHOURS, II, IINC, &
             &IJUMP, ILEN, ILENF, ILENG, ILEVEL, &
             &ILEVLC, ILOCLV, IM1, IMIN, IMM, IMTS, INF, &
             &IPARAM, IPROCA, IPT,IPTA,IPTI,IPTL,IPTQ,IPTO3,&
             &IRCV, ISEC, ISHMAX, ISKIP, ISND, &
             &ISP, IST, ISTAT, ITAG, IWORD, IYYMMD, &
             &IYYYY, IYYYY1, J, JA, JCODE, JF, JFLOOP, &
             &JLEV, JM, JN, IMUL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDIV, LLGEOP, LLMSLP, LLRHUM, LLSHUM, LLTEMP, LLVOR, LLVWND

LOGICAL :: LLCOM
INTEGER_M :: IDIMG, INFL, INFD(NPROC), IFLDOFF(NPROC)

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

ILENF = NSPEC2G
ILENG = NDLON*NDGL

!*       1.1 PREPARE FDB      

IF(NOUTTYPE == 2) THEN
  CALL PREPFDB
ENDIF

!*       1.3   CHECK WHICH PARAMETRS REQUESTED.

LLMSLP = .FALSE.
LLVOR  = .FALSE.
LLDIV  = .FALSE.
LLTEMP = .FALSE.
LLGEOP = .FALSE.
LLVWND = .FALSE.
LLSHUM = .FALSE.
LLRHUM = .FALSE.
IF(LMSLP) LLMSLP = .TRUE.
DO J=1,NO3DSP
  IF(M3DSPP(J) == NGRBZ ) LLGEOP = .TRUE.
  IF(M3DSPP(J) == NGRBT ) LLTEMP = .TRUE.
  IF(M3DSPP(J) == NGRBQ ) LLSHUM = .TRUE.
  IF(M3DSPP(J) == NGRBW ) LLVWND = .TRUE.
  IF(M3DSPP(J) == NGRBVO) LLVOR  = .TRUE.
  IF(M3DSPP(J) == NGRBD ) LLDIV  = .TRUE.
  IF(M3DSPP(J) == NGRBR ) LLRHUM = .TRUE.
ENDDO
IF(LLSHUM.AND..NOT.LSPQ) THEN
  CALL ABOR1('WRPLPPG: LLSHUM=.TRUE.,LSPQ=.FALSE.')
ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON PRESSURE LEVELS.
!              ---------------------------------------

IF(NOUTTYPE == 2) THEN
  ISTAT = ISETVALFDB(NFDBREF,'repr','sh')
  ISTAT = ISETVALFDB(NFDBREF,'levt','p')
ENDIF



! Build list of spectral fields to be output

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to send this field
!   4 - local level for sending bset
!   5 - processor directed to perform grib output

ISHMAX = 0

!     GEOPOTENTIAL.

IF (LLGEOP) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBZ
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     TEMPERATURE.

IF (LLTEMP) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBT
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     SPECIFIC HUMIDITY.

IF (LLSHUM) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBQ
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     VERTICAL VELOCITY.

IF (LLVWND) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBW
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     VORTICITY.

IF (LLVOR) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBVO
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     DIVERGENCE.

IF (LLDIV) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBD
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     RELATIVE HUMIDITY.

IF (LLRHUM) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBR
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     SEA PRESSURE.

IF (LLMSLP) THEN
  ISHMAX = ISHMAX+1
  IGRIBIOSH(1,ISHMAX) = 151
  IGRIBIOSH(2,ISHMAX) = 1
  IGRIBIOSH(3,ISHMAX) = NBSETSP
  IGRIBIOSH(4,ISHMAX) = 1
ENDIF

! Now determine which nodes will be responsible for performing output
! using a simple modulo function

DO J=1,ISHMAX
  IGRIBIOSH(5,J) = MOD(J-1,NSTROUT)+1
ENDDO

IF( NOUTTYPE /= 2.AND. ISHMAX > 0 )THEN
  CLFNSH = CFNPL
  IF (NSTEP < 0) THEN
    CLFNSH(10:10) = '-'
    IINC = ABS(NSTEP)
  ELSEIF (NCONF/100 == 1) THEN
    IMTS = NINT(REAL(NSTEP,JPRB)*TSTEP/60._JPRB)
    IINC = (IMTS/60)*100+MOD(IMTS,60)
  ELSEIF (LINC) THEN
    IINC = NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
  ELSE
    IINC = NSTEP
  ENDIF
!       WRITE(CLFNSH(7:9),'(I3.3)') NSIM4D
!       WRITE(CLFNSH(11:14),'(I4.4)') IINC
  CLFNSH(1:NLPATH+4) = CFNSH(1:NLPATH+4)
  CLFNSH(4:5) = 'PL'
  WRITE(CLFNSH(NLPATH+5:),'(''+'',I6.6)') IINC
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

!    Fill send buffer

    IF( IBSET == MYSETV )THEN
      IF    ( IPARAM == NGRBZ )THEN

!     GEOPOTENTIAL.

        DO J=1,NSPEC2
          ZFPDAT1(J)=SPAUX(ILOCLV,J,1)
        ENDDO
      ELSEIF( IPARAM == NGRBT )THEN

!     TEMPERATURE.

        DO J=1,NSPEC2
          ZFPDAT1(J)=SPT(ILOCLV,J)
        ENDDO
      ELSEIF( IPARAM == NGRBQ )THEN

!     SPECIFIC HUMIDITY.

        DO J=1,NSPEC2
          ZFPDAT1(J)=SPQ(ILOCLV,J)
        ENDDO
      ELSEIF( IPARAM == NGRBW )THEN

!     VERTICAL VELOCITY.

        DO J=1,NSPEC2
          ZFPDAT1(J)=SPAUX(ILOCLV,J,3)
        ENDDO
      ELSEIF( IPARAM == NGRBVO )THEN

!     VORTICITY.
        DO J=1,NSPEC2
          ZFPDAT1(J)=SPVOR(ILOCLV,J)
        ENDDO
      ELSEIF( IPARAM == NGRBD )THEN

!     DIVERGENCE.

        DO J=1,NSPEC2
          ZFPDAT1(J)=SPDIV(ILOCLV,J)
        ENDDO
      ELSEIF( IPARAM == NGRBR )THEN

!     RELATIVE HUMIDITY.

        DO J=1,NSPEC2
          ZFPDAT1(J)=SPAUX(ILOCLV,J,2)
        ENDDO
      ELSEIF( IPARAM == 151 )THEN

!     SEA PRESSURE.

        DO J=1,NSPEC2
          ZFPDAT1(J)=SPSP(J)
        ENDDO
      ELSE
        CALL ABOR1(' WRPLPP: SH INVALID IPARAM ')
      ENDIF

!     Send data 

      IF( NSPEC2 > 0.AND. NPROC > 1 )THEN
        ISND = IGRIBIOSH(5,JF)
        ITAG = MTAGDISTSP
        CALL MPL_SEND(ZFPDAT1(1:NSPEC2),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='WRPLPPG:')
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

!      receive spectral field

      DO JA=1,NPRTRW
        ILEN = NPOSSP(JA+1)-NPOSSP(JA)
        IF( ILEN > 0.AND. NPROC > 1 )THEN
          CALL SET2PE(IRCV,0,0,JA,IBSET)
          ITAG = MTAGDISTSP
          CALL MPL_RECV(ZFPDAT1(NPOSSP(JA):NPOSSP(JA+1)-1), &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRPLPP:')
        ENDIF
      ENDDO
!     reorder spectral field into required grib format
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
          IF(JM > 0) THEN
            ZFPDAT(II+2) = ZFPDAT1(ISP)
          ELSE
            ZFPDAT(II+2) = _ZERO_
          ENDIF
          II = II+2
        ENDDO
      ENDDO
!     output
      CALL MODNSEC(IPARAM,ILEVEL,'SH','PL',ZFPDAT)
      CALL GRIBEX(NSEC0,NSEC1,NSEC2SPP,RSEC2,NSEC3,RSEC3,NSEC4,&
       &ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
      IF( NOUTTYPE == 2 )THEN
        WRITE(CLPAR,'(I3.3)') NSEC1(6)
        ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
        IF(NSEC1(7) == 210) THEN
          WRITE(CLEVEL,'(A2,I2.2)') '0.',NSEC1(8)
        ELSE
          WRITE(CLEVEL,'(I4.4)') NSEC1(8)
        ENDIF
        ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
        ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
        IF(ISTAT /= 0) THEN
          WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
          CALL ABOR1('WRPLPPG :CALLS IWRITEFDB')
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
         & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRPLPPG:')
        CALL MPL_RECV(IGRIB(1:IWORD), &
         & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRPLPPG:')
        CALL PPBUFFER(CLFNSH,IGRIB,IWORD)
      ELSEIF( MYPROC == IRCV )THEN
        ISND=1
        CALL MPL_SEND(IWORD, &
         & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRPLPPG:')
        CALL MPL_SEND(IGRIB(1:IWORD), &
         & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRPLPPG:')
      ENDIF
    ENDIF
  ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

  IF( NPROC > 1 )THEN
    CALL MPL_BARRIER(CDSTRING=' WRPLPPG:')
  ENDIF

ENDDO


!      -----------------------------------------------------------

!*       3.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

IF (LGPUA) THEN
  IF(NOUTTYPE == 2) THEN
    ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
    ISTAT = ISETVALFDB(NFDBREF,'levt','p')
  ENDIF


!*       3.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT = 1

  IPTQ  = -99999
  IPTO3 = -99999
  IPTL  = -99999
  IPTI  = -99999
  IPTA  = -99999
  IPT = 1
  IF (LGPQ) THEN
    IPTQ = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPO3) THEN
    IPTO3 = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPL) THEN
    IPTL = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPI) THEN
    IPTI = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPA) THEN
    IPTA = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  ICOUNT = 0
  DO JCODE=1,NO3DGGP
    ICODE = M3DGGP(JCODE)
    IF    (ICODE == NGRBQ  ) THEN
      IPT = IPTQ-1
    ELSEIF(ICODE == NGRBO3  ) THEN
      IPT = IPTO3-1
    ELSEIF(ICODE == NGRBCLWC) THEN
      IPT = IPTL-1
    ELSEIF(ICODE == NGRBCIWC) THEN
      IPT = IPTI-1
    ELSEIF(ICODE == NGRBCC  ) THEN
      IPT = IPTA-1
    ELSE
      WRITE(NULOUT,'('' WRPLPPG - GRIB CODE UNKNOWN '')')
      WRITE(NULOUT,'('' GRIB CODE = '',I3.3)') ICODE
      CALL ABOR1('WRPLPPG - GRIB CODE UNKNOWN ')
    ENDIF
    DO JLEV=1,NOPLEV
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
    ISENDU(J) = MOD(J-1,NSTROUT)+1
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
    IFLDOUT = IFIELDST
  ELSE
    IFLDOUT = MIN(NFLDOUT,IFIELDST)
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

  DO JFLOOP=1,IFIELDST,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

    DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)
      IGRIBCD = IGRIBU(JF)
      ILEVEL  = ILEVELU(JF)
      II=0
      DO IST=1,NGPTOT,IJUMP
        IEND  = MIN(IST+IJUMP-1,NGPTOT)
        ISKIP = IEND-IST+1
        DO J=IST,IEND
!mf This needs changing. Gridpoint buffers should be accessed using SC2RDG.
          ZREAL(J) = GAUXBUF%GPBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
        ENDDO
        II = II+NFPAUXB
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

!*       5.3   WRITE FIELDS

        CALL MODNSEC(IGRIBCD,ILEVEL,'GG','PL',ZFPDAT)
        CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,&
         &ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

        IF (IERR > 0) THEN
          WRITE(NULOUT,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
          CALL ABOR1(' PB IN WRPLPPG (GRIBEX) ')
        ENDIF
        IF(NOUTTYPE == 2) THEN
          WRITE(CLPAR,'(I3.3)') NSEC1(6)
          ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
          IF(NSEC1(7) == 210) THEN
            WRITE(CLEVEL,'(A2,I2.2)')  '0.',NSEC1(8)
          ELSE
            WRITE(CLEVEL,'(I4.4)')  NSEC1(8)
          ENDIF
          ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
          ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
          IF(ISTAT /= 0) THEN
            WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
            CALL ABOR1('WRPLPPG 5.3')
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
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRPLPPG:')
          CALL MPL_RECV(IGRIG(1:IWORD), &
           & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRPLPPG:')
          CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
        ELSEIF( MYPROC == IRCV )THEN
          ISND=1
          CALL MPL_SEND(IWORD, &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRPLPPG:')
          CALL MPL_SEND(IGRIG(1:IWORD), &
           & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='WRPLPPG:')
        ENDIF
      ENDIF

    ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING=' WRPLPPG:')
    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRPLPPG
