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
!     ------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETW   ,MYSETV   ,
     &            NSTROUT  ,NFLDOUT  ,NOUTTYPE ,NPROCM   ,NUMLL    ,
     &            NPTRLL   ,NBSETLEV ,NVMODIST ,NBSETSP  ,NCOMBFLEN
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NSTOP    ,NPROC    ,
     &            NPRTRW   ,LIOGPP   ,LIOGPUA  ,LSPRT    ,LOBSC1   ,
     &            LMESSP   ,NSTEPINI
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NFTHER   ,
     &            NPROMA   ,NFGPUA   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,
     &            NS3D     ,NS2D     ,LGPUA    ,LGPQ     ,LGPO3    ,
     &            LGPL     ,LGPI     ,LGPA     ,LSPO3
      USE YOMGC    , ONLY : OROG
      USE YOMDPHY  , ONLY : NGP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPO3     ,SPSP     ,SPOR
      USE YOMDYN   , ONLY : TSTEP
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNRF    ,CFNAN    ,
     &            CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,CFNCGL   ,
     &            CFNSKFY  ,CFNSKFZ  ,LINC     ,NFDBREF  ,NLPATH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NGPTOTG
      USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,
     &            LMADIA   ,LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,
     &            LTWCGL
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU  ,NIOGPP   ,
     &            NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,NEXPBGP
      USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
      USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,
     &            NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NLOCGRB  ,
     &            NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBAT   ,
     &            NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBVO   ,NGRBSWL1 ,
     &            NGRBSD   ,NGRBLSP  ,NGRBCP   ,NGRBSF   ,NGRBLNSP ,
     &            NGRBD    ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,NGRBE    ,
     &            NGRBSWL3 ,NGRBSRC  ,NGRBO3   ,NGRBRO   ,NGRBSWL4 ,
     &            NGRBCSF  ,NGRBLSF  ,NGRBFSR  ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMPPC   , ONLY : M2DGGP   ,M3DSPM   ,M3DGGM   ,NO2DGG   ,
     &            NO3DSPM  ,NO3DGGM  ,LRSUP
      USE YOMNMIA  , ONLY : NVMODT   ,NTIDL    ,NTIDMAX  ,LNMIRQ   ,
     &            LEXTIDE
      USE YOMNMIB  , ONLY : TIDE
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMSKF   , ONLY : MSKFVEC  ,LTWSKFY  ,LTWSKFZ

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFNRF*30,CLFANA*30,CLR1*5,CLR2*4
      CHARACTER CLFBGV*30
      CHARACTER CLFCGL*30
      CHARACTER CLFSKF*30
      CHARACTER CLFNGG*30
      CHARACTER CLFGRA*30
      CHARACTER CLFINC*30
      CHARACTER CLFDEP*20
      CHARACTER CLBL0*8,CLDATA*1,CLSTEP*6,CLPAR*3,CLEVEL*4
      CHARACTER CLDATE*8,CLTIME*2,CLENSFNB*3
      CHARACTER CLSENSJ*1,CLSENSI*2
      REAL ZFPDAT(NSPEC2G)
      REAL ZFPDAT1(NSPEC2G)
      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZBUF (NDLON*(NDGL+2))
      REAL, ALLOCATABLE :: ZGP(:,:)
      INTEGER IGRIB(2*NSPEC2G),IGRIG(NDLON*NDGL)
      INTEGER ILMO(12),IFLDPT(NGP)
      INTEGER IFLDGB(NGP)
      INTEGER IFLDPTU(NFGPUA),IGRIBU(NFGPUA),ILEVELU(NFGPUA)
      INTEGER ISENDU(NFGPUA)
      INTEGER IBLO1(18),IDDR(30)
      INTEGER IGRIBIOGG(2,NO2DGG+1)
      INTEGER IGRIBIOSH(5,NS3D*NFLEVG+NS2D)
#include "fcttim.h"

      INTERFACE
#include "extgpf.h"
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
      ILENG = NDLON*NDGL

!*       1.1   PREPARE FDB

      IF(NOUTTYPE.EQ.2) THEN
        IF(NTOTENS.GT.0) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','enfo')
          WRITE(CLENSFNB,'(I3.3)') NENSFNB
          ISTAT = ISETVALFDB(NFDBREF,'ensemble',CLENSFNB)
        ENDIF   
        IF(NLOCGRB.EQ.7) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','sens')
          WRITE(CLSENSJ,'(I1.1)') NJDIAG
          WRITE(CLSENSI,'(I2.2)') NJITER
          ISTAT = ISETVALFDB(NFDBREF,'diagnostic',CLSENSJ)
          ISTAT = ISETVALFDB(NFDBREF,'iteration',CLSENSI)
        ENDIF   
        IF(CTYPE.EQ.'fg') THEN
          IDD    = NDD(NINDAT)
          IMM    = NMM(NINDAT)
          IYYYY  = NCCAA(NINDAT)
          IHOUR1 = MOD(IHOUR+NCTH(NSSSSS),24)
          IF(IHOUR+NCTH(NSSSSS).GE.24) THEN
            CALL UPDCAL(IDD,IMM,IYYYY,1,ID1,IM1,IYYYY1,ILMO,NULOUT)
          ELSE
            ID1    = IDD
            IM1    = IMM
            IYYYY1 = IYYYY
          ENDIF
          IYYMMD = ID1+100*IM1+10000*IYYYY1
          WRITE(CLDATE,'(I8.8)') IYYMMD
          ISTAT = ISETVALFDB(NFDBREF,'date',CLDATE)
          WRITE(CLTIME,'(I2.2)') IHOUR1
          ISTAT = ISETVALFDB(NFDBREF,'time',CLTIME)
        ENDIF   
        IF(CTYPE.EQ.'fc'.AND.LOBSC1) THEN
          IDD    = NDD(NINDAT)
          IMM    = NMM(NINDAT)
          IYYYY  = NCCAA(NINDAT)
          IHOURS=NSSSSS/3600
          IHOUR1=IHOURS-NSTEPINI
          IHOUR=IHOUR+NSTEPINI
          IF(IHOUR1.LT.0) THEN
             IHOUR1=IHOUR1+24
             CALL UPDCAL(IDD,IMM,IYYYY,-1,ID1,IM1,IYYYY1,ILMO,NULOUT)
          ELSE
             IYYYY1=IYYYY
             IM1=IMM
             ID1=IDD
          ENDIF
          IYYMMD = ID1+100*IM1+10000*IYYYY1
          WRITE(CLDATE,'(I8.8)') IYYMMD
          ISTAT = ISETVALFDB(NFDBREF,'date',CLDATE)
          WRITE(CLTIME,'(I2.2)') IHOUR1
          ISTAT = ISETVALFDB(NFDBREF,'time',CLTIME)
        ENDIF
        WRITE(CLSTEP,'(I6.6)') IHOUR
        ISTAT = ISETVALFDB(NFDBREF,'step',CLSTEP)
      ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------

      IF(NOUTTYPE.EQ.2.AND.NO3DSPM.NE.0) THEN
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
      IF(NO3DSPM.GT.0) THEN

!     VORTICITY.

        IGRIBCD = NGRBVO
        IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD).LE.NO3DSPM) THEN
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
        IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD).LE.NO3DSPM) THEN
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
          IF (JVAR.EQ.1) THEN
            IPAR = NGRBT
          ELSEIF (JVAR.EQ.2) THEN
            IPAR = NGRBQ
          ELSEIF (JVAR.EQ.3 .AND. LSPO3) THEN
            IPAR = NGRBO3
          ELSE
            IPAR = 999
          ENDIF

          IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IPAR).LE.NO3DSPM) THEN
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
        IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD).LE.NO3DSPM) THEN
          ISHMAX = ISHMAX+1
          IGRIBIOSH(1,ISHMAX) = IGRIBCD
          IGRIBIOSH(2,ISHMAX) = 1
          IGRIBIOSH(3,ISHMAX) = NBSETSP
          IGRIBIOSH(4,ISHMAX) = 1
        ENDIF

!     SPECTRAL OROGRAPHY.

        IGRIBCD = NGRBZ
        IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD).LE.NO3DSPM) THEN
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

        IF(NOUTTYPE.NE.2 .AND. ISHMAX.GT.0 )THEN      

!      Open output file

          IF (LTRREF) THEN

            CLR1 = CFNRF(1:5)
            CLR2 = CFNRF(6:9)
            IF (NSTEP.LT.0) THEN
              WRITE(CLFNRF,'(A5,A4,I7.6)') CLR1,CLR2,NSTEP
            ELSE
              IF (LINC) THEN
                IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
              ELSE
                IINC = NSTEP
              ENDIF
              WRITE(CLFNRF,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
            ENDIF
            CLFNSH=CLFNRF

          ELSEIF(LTWANA) THEN

            CLFANA = CFNAN
            IF (NSTEP.LT.0) THEN
              CLFANA(10:10) = '-'
              IINC = ABS(NSTEP)
            ELSEIF (NCONF/100.EQ.1) THEN
              IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
              IINC = (IMTS/60)*100+MOD(IMTS,60)
            ELSE
              IINC = NSTEP
            ENDIF
            WRITE(CLFANA(7:9),'(I3.3)') NSIM4D
            WRITE(CLFANA(11:),'(I6.6)') IINC
            CLFNSH=CLFANA

          ELSEIF(LTWINC) THEN

            CLFINC = CFNIN
            IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
            IINC = (IMTS/60)*100+MOD(IMTS,60)
            WRITE(CLFINC(7:9),'(I3.3)') NSIM4D
            WRITE(CLFINC(11:),'(I6.6)') IINC
            CLFNSH=CLFINC

          ELSEIF(LTWGRA) THEN

            CLFGRA = CFNGR
            IF (NSTEP.LT.0) THEN
              CLFGRA(10:10) = '-'
              IINC = ABS(NSTEP)
            ELSEIF (NCONF/100.EQ.1) THEN
              IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
              IINC = (IMTS/60)*100+MOD(IMTS,60)
            ELSEIF (IABS(NCONF)/100.EQ.8) THEN
              CLFGRA(10:10) = '-'
              IINC = NSTOP-NSTEP
            ELSE
              IINC = NSTEP
            ENDIF
            WRITE(CLFGRA(7:9),'(I3.3)') NSIM4D
            WRITE(CLFGRA(11:),'(I6.6)') IINC
            CLFNSH=CLFGRA

          ELSEIF(LMADIA) THEN

            CLFDEP = CFNDEP
            IF (NSTEP.LT.0) THEN
              CLFDEP(10:10) = '-'
              IINC = ABS(NSTEP)
            ELSEIF (NCONF/100.EQ.1) THEN
              IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
              IINC = (IMTS/60)*100+MOD(IMTS,60)
            ELSE
              IINC = NSTEP
            ENDIF
            WRITE(CLFDEP(7:9),'(I3.3)') NSIM4D
            WRITE(CLFDEP(11:),'(I6.6)') IINC
            CLFNSH=CLFDEP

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
            IF (NSTEP.LT.0) THEN
              WRITE(CLFNSH(NLPATH+5:),'(I5.4)') NSTEP
            ELSE
              IF (LINC) THEN
                IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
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

        IF( NOUTTYPE.EQ.1 )THEN
          IFLDOUT = 1
        ELSE
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = ISHMAX
          ELSE
            IFLDOUT = MIN(NFLDOUT,ISHMAX)
          ENDIF
          IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN/NSPEC2G)*NSTROUT))
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ENDIF

        DO JFLOOP=1,ISHMAX,IFLDOUT

          DO JF=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDOUT-1)
            IPARAM = IGRIBIOSH(1,JF)
            ILEVEL = IGRIBIOSH(2,JF)
            IBSET  = IGRIBIOSH(3,JF)
            ILOCLV = IGRIBIOSH(4,JF)
            IF( IBSET.EQ.MYSETV )THEN
              IF    ( IPARAM.EQ.NGRBZ )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPOR(J)
                ENDDO
              ELSEIF( IPARAM.EQ.NGRBT )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPT(ILOCLV,J)
                ENDDO
              ELSEIF( IPARAM.EQ.NGRBQ )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPQ(ILOCLV,J)
                ENDDO
              ELSEIF( IPARAM.EQ.NGRBO3 )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPO3(ILOCLV,J)
                ENDDO
              ELSEIF( IPARAM.EQ.NGRBVO )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPVOR(ILOCLV,J)
                ENDDO
              ELSEIF( IPARAM.EQ.NGRBLNSP )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPSP(J)
                ENDDO
              ELSEIF( IPARAM.EQ.NGRBD )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPDIV(ILOCLV,J)
                ENDDO
              ELSE
                WRITE(NULERR,'(A,I6)')
     &           ' WRMLPPG: SH INVALID IPARAM ',IPARAM
                CALL ABOR1(' WRMLPPG: SH INVALID IPARAM ')
              ENDIF
              IF( NSPEC2.GT.0 )THEN
                ISND = IGRIBIOSH(5,JF)
                ITAG = MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
                IF( NPROC.GT.1 )THEN
                  CALL MPE_SEND(ZFPDAT1,NSPEC2,MREALT,NPRCIDS(ISND),
     &                          ITAG,0,0,0,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' WRMLPPG : SH ERROR IN MPE_SEND')
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDDO

! For those spectral fields my processor is assigned to output,
! gather the field from the required processors, and then output.

          DO JF=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDOUT-1)
            IF( IGRIBIOSH(5,JF).EQ.MYPROC )THEN
              IPARAM = IGRIBIOSH(1,JF)
              ILEVEL = IGRIBIOSH(2,JF)
              IBSET  = IGRIBIOSH(3,JF)
              IPARAMO=IPARAM
              ILEVELO=ILEVEL

! In case of 2-D model, LNSP contains Z and is output'ed as
! Z, model level 2
              IF(NFLEVG.EQ.1.AND.IPARAM.EQ.NGRBLNSP)THEN
                IPARAM=NGRBZ
                ILEVEL=2
              ENDIF           

!      Receive spectral field

              DO JA=1,NPRTRW
                ILEN = NPOSSP(JA+1)-NPOSSP(JA)
                IF( ILEN.GT.0 )THEN
                  CALL SET2PE(IRCV,0,0,JA,IBSET)
                  ITAG = MTAGDISTSP+(IPARAMO*NFLEVG+ILEVELO)
     &                  *NPROC+IRCV
                  IF( NPROC.GT.1 )THEN
                    CALL MPE_RECV(ZFPDAT1(NPOSSP(JA)),ILEN,MREALT,
     &                            NPRCIDS(IRCV),ITAG,0,0,
     &                            0,ILENR,ISENDER,ITAGR,IERR)
                    IF( IERR.LT.0 )THEN
                      CALL ABOR1(' WRMLPPG : SH ERROR IN MPE_RECV')
                    ENDIF
                  ENDIF
                ENDIF
              ENDDO

!     Reorder spectral field into required grib format

              DO J=1,NSPEC2G
                ZFPDAT(J) = 0.
              ENDDO
              II = 0
              DO JM=0,NSMAX
                IPROCA = NPROCM(JM)
                DO JN=JM,NSMAX
                  ISP = NDIM0G(JM)+(JN-JM)*2
                  II = II+1
                  ZFPDAT(II) = ZFPDAT1(ISP)
                  ISP = ISP+1
                  II = II+1
                  IF(JM.NE.0) THEN
                    ZFPDAT(II) = ZFPDAT1(ISP)
                  ELSE
                    ZFPDAT(II) = 0.0
                  ENDIF
                ENDDO
              ENDDO

!      Write out field

              CALL MODNSEC(IPARAM,ILEVEL,'SH','ML',ZFPDAT)
              CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,
     &                    ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
              IF (IERR.GT.0) THEN
                WRITE(NULERR,'(A,I3)')
     &           ' RETURN CODE FOR GRIBEX ',IERR
                CALL ABOR1(' PB IN WRMLPPG (GRIBEX) ') 
              ENDIF
              IF( NOUTTYPE.EQ.2 )THEN
                WRITE(CLPAR,'(I3.3)') NSEC1(6)
                ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                WRITE(CLEVEL,'(I4.4)') NSEC1(8)
                ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
                IF(ISTAT.NE.0) THEN
                  WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                  CALL ABOR1('WRMLPPG: WRITEFDB')
                ENDIF   
              ELSE
                CALL PPBUFFER(CLFNSH,IGRIB,IWORD)
              ENDIF
            ENDIF
          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPG: SH ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
        ENDDO

      ENDIF  

!*       2.7   CODE AND WRITE OUT TIDAL FILE (IN PSEUDO-GRIB)

      IGRIBCD = NGRBAT
      IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD).LE.NO3DSPM) THEN

!*       2.7.1   MESSAGE PASSING VERSION : GATHER TIDAL WAVE CONTRIBUTIONS ON
!                ONE PE. THIS PE WILL WRITE OUT THE COMPLETE TIDAL FILE

        IF (LNMIRQ.AND.LEXTIDE.AND.LMESSP.AND.NPROC.GT.1) THEN
          CALL COMTIDE(TIDE,-1)
        ENDIF
        LLWRITETIDAL=.NOT.LMESSP.OR.
     &   (LMESSP.AND.NPROCM(1).EQ.MYSETW.AND.NVMODIST(1,MYSETV).EQ.1)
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
          CALL CODEPS(CLBL0,CLDATA,ILENCH,TIDE(1,1,2),ILENRE,IDDR,
     &     ILENIN,IBYTE,LLDAT,ILENLO,IBLO1,IGRIB,IDIM,
     &     IRSERV,IBIT,IWORD,IROUND,IERR)
          IF(NOUTTYPE.EQ.2) THEN
            WRITE(CLPAR,'(I3.3)') IBLO1(5)
            ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
            WRITE(CLEVEL,'(I4.4)') 1
            ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
            ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
            IF(ISTAT.NE.0) THEN
              WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
              CALL ABOR1('WRMLPPG 2.7')
            ENDIF   
          ENDIF
        ELSE
          WRITE(NULOUT,'(A)')
     &     ' P.P. OF TIDAL FIELD REQUESTED BUT NOT AVAILABLE !!!'
        ENDIF   
      ENDIF

!      -----------------------------------------------------------

      LLWRSURF = .NOT.(LTWBGV.OR.LTWCGL.OR.LTWSKFY.OR.LTWSKFZ) .AND.
     &     (LRSUP.AND.(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.
     &      NCONF.EQ.151.OR.NCONF.EQ.131.OR.NCONF.EQ.101)

      IF (LMESSP.AND.(LGPUA.OR.LLWRSURF)) THEN
        ALLOCATE (ZGP(NPROMA,MAX(NGP,NFGPUA)))
      ENDIF

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

      IF ( LLWRSURF ) THEN

        IF(NOUTTYPE.EQ.2) THEN
          ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
          ISTAT = ISETVALFDB(NFDBREF,'levt','s')
        ENDIF


!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

        IF(LMESSP) THEN
          IFPT = 1
          IPTS = NGPTOT
          ILPT = NGPTOT
        ELSE
          IFPT = NLOEN(1)+1
          IPTS = 0
          DO JGL=1,NDGL
            IPTS = IPTS+NLOEN(JGL)
          ENDDO
          ILPT = IFPT+IPTS-1
        ENDIF  

        INUMFLD = NMAXGCOD
        IPT     = 0
        IGGMAX=0
        DO JCODE=1,NO2DGG
          ICODE = M2DGGP(JCODE)
          IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,ICODE)
          IF(IPOS.LE.INUMFLD) THEN
            IPT = IPT+1
            IFLDPT(IPT) = NFLDPTP(IPOS)
            IFLDGB(IPT) = ICODE
            IGGMAX = IGGMAX+1
            IGRIBIOGG(1,IGGMAX) = ICODE
          ELSE
            IF(ICODE.NE.NGRBZ) THEN
              WRITE(NULOUT,'(A,I4,A)') ' WRMLPP - GRIB CODE ',ICODE,
     &                                 ' NOT FOUND '
            ELSE
            ENDIF
          ENDIF
        ENDDO
        ICODE = NGRBZ
        IFOUND  = ISRCHEQ(NO2DGG,M2DGGP,1,ICODE)
        IF(IFOUND.LE.NO2DGG) THEN
          IGGMAX = IGGMAX+1
          IGRIBIOGG(1,IGGMAX) = ICODE
        ENDIF  


! Now determine which nodes will be responsible for performing output
! using a simple modulo function

        DO J=1,IGGMAX
          IGRIBIOGG(2,J) = MOD(J-1,NSTROUT)+1
        ENDDO

        IF(NOUTTYPE.NE.2 .AND. IGGMAX.GT.0 ) THEN
          CLFNGG = ' '
          CLR1 = CFNGG(1:5)
          CLR2 = CFNGG(6:9)
          IF (LINC) THEN
            IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC = NSTEP
          ENDIF
          IF (NSTEP.LT.0) THEN
            WRITE(CLFNGG,'(A5,A4,I5.4)') CLR1,CLR2,NSTEP
          ELSE
            WRITE(CLFNGG,'(A5,A4,''+'',I6.6)') CLR1,CLR2,IINC
          ENDIF
          CALL PPOPEN(CLFNGG)
        ENDIF

        IF( NOUTTYPE.EQ.1 )THEN
          IFLDOUT = 1
        ELSE
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = IGGMAX
          ELSE
            IFLDOUT = MIN(NFLDOUT,IGGMAX)
          ENDIF
          IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN/NGPTOTG)*NSTROUT))
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ENDIF

        IFIELDST = IPT

        DO JFLOOP=1,IGGMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

          DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)
            IGRIBCD = IGRIBIOGG(1,JF)
            IF(LMESSP) THEN
              IF( IGRIBCD.EQ.NGRBZ )THEN
                DO JROF=1,NGPTOT
                  ZREAL(JROF) = OROG(JROF)
                ENDDO
              ELSE
                IPCT=1
                DO JSTGLO=1,NGPTOT,NPROMA
                  IST=1
                  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
                  CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &             GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &             IST,IEND,NPCKFGP,NEXPBGP,ZGP)
                  DO J=JSTGLO,JSTGLO+IEND-IST
                    ZREAL(J)=ZGP(J-JSTGLO+1,IFLDPT(JF))
                  ENDDO  
                ENDDO
              ENDIF
            ELSE
              IF( IGRIBCD.EQ.NGRBZ )THEN
                IND = IFPT-1
                DO JGL=1,NDGL
                  DO JL=1,NLOEN(JGL)
                    ZREAL(IND+JL) = OROG(JL+NSTAGP(JGL))
                  ENDDO  
                  IND = IND+NLOEN(JGL)
                ENDDO
              ELSE    
                IBF = JF
                IEF = JF
                INF = 1
                CALL EXTGPF(INF,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &               GPPBUF,NLENGPPB,NSTAGPPB,IFLDPT,IBF,
     &               NPCKFGP,NEXPBGP,ZREAL)
              ENDIF
            ENDIF       

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

            ZD1 = 0.07
            ZD2 = 0.21
            ZD3 = 0.72
            ZD4 = 1.89
            IF = JF
            IF    (IFLDGB(IF).EQ.NGRBSWL1 ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBSD  ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBLSP ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBCP  ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBSF  ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBSWL2) THEN
              ZSCALE = 1.0E-3*ZD1/ZD2
            ELSEIF(IFLDGB(IF).EQ.NGRBSR  ) THEN
              ZSCALE = 1./RG
            ELSEIF(IFLDGB(IF).EQ.NGRBE   ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBSWL3) THEN
              ZSCALE = 1.0E-3*ZD1/ZD3
            ELSEIF(IFLDGB(IF).EQ.NGRBSRC ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBRO  ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBSWL4) THEN
              ZSCALE = 1.0E-3*ZD1/ZD4
            ELSEIF(IFLDGB(IF).EQ.NGRBCSF ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBLSF ) THEN
              ZSCALE = 1.0E-3
            ELSEIF(IFLDGB(IF).EQ.NGRBFSR ) THEN
              ZSCALE = 1./RG
            ELSEIF(IFLDGB(IF).EQ.NGRBSDOR) THEN
              ZSCALE = 1./RG
            ELSE
              ZSCALE = 1.0
            ENDIF
            IF(ZSCALE.NE.1.0) THEN
              DO J=IFPT,ILPT
                ZREAL(J) = ZREAL(J)*ZSCALE
              ENDDO  
            ENDIF

            CALL OSNDGPF(ZREAL,IGRIBCD,0,IGRIBIOGG(2,JF))

          ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

          DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)

            IF( IGRIBIOGG(2,JF).EQ.MYPROC )THEN

              IGRIBCD = IGRIBIOGG(1,JF)

              CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,0)

!*       4.3   WRITE SURFACE FIELDS

              CALL MODNSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
              CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &                    ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

              IF (IERR.GT.0) THEN
                WRITE(NULERR,'(A,I3)')
     &           ' RETURN CODE FOR GRIBEX ',IERR
                CALL ABOR1(' PB IN WRMLPPG (GRIBEX) ') 
              ENDIF

              IF(NOUTTYPE.EQ.2) THEN
                WRITE(CLPAR,'(I3.3)') NSEC1(6)
                ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                WRITE(CLEVEL,'(I4.4)') 0
                ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                IF(ISTAT.NE.0) THEN
                  WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                  CALL ABOR1('WRMLPPG 4.3')
                ENDIF   
              ELSE
                CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
              ENDIF
            ENDIF

          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPG: GG ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF

        ENDDO

      ENDIF  


!      -----------------------------------------------------------

!*       5.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

      IF (LGPUA) THEN
        IF(NOUTTYPE.EQ.2) THEN
          ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
          ISTAT = ISETVALFDB(NFDBREF,'levt','m')
        ENDIF


!*       5.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

        IF(LMESSP) THEN
          IFPT = 1
          IPTS = NGPTOT
          ILPT = NGPTOT
        ELSE
          IFPT = NLOEN(1)+1
          IPTS = 0
          DO JGL=1,NDGL
            IPTS = IPTS+NLOEN(JGL)
          ENDDO
          ILPT = IFPT+IPTS-1
        ENDIF  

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
          IF    (ICODE.EQ.NGRBQ   ) THEN
            IPT = IPTQ-1
          ELSEIF(ICODE.EQ.NGRBO3 ) THEN
            IPT = IPTO3-1
          ELSEIF(ICODE.EQ.NGRBCLWC) THEN
            IPT = IPTL-1
          ELSEIF(ICODE.EQ.NGRBCIWC) THEN
            IPT = IPTI-1
          ELSEIF(ICODE.EQ.NGRBCC  ) THEN
            IPT = IPTA-1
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
         
        IF(NOUTTYPE.NE.2 .AND. IFIELDST.GT.0 ) THEN
          CLFNGG = ' '
          CLR1 = CFNGG(1:5)
          CLR2 = CFNGG(6:9)
          IF (LINC) THEN
            IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
          ELSE
            IINC = NSTEP
          ENDIF
          IF (NSTEP.LT.0) THEN
            WRITE(CLFNGG,'(A5,A4,I5.4)')
     &        CLR1,CLR2,NSTEP
          ELSE
            WRITE(CLFNGG,'(A5,A4,''+'',I6.6)')
     &        CLR1,CLR2,IINC
          ENDIF
          CALL PPOPEN(CLFNGG)
        ENDIF

        IF( NOUTTYPE.EQ.1 )THEN
          IFLDOUT = 1
        ELSE
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT=IFIELDST
          ELSE
            IFLDOUT=MIN(NFLDOUT,IFIELDST)
          ENDIF
          IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN/NGPTOTG)*NSTROUT))
          IF( NPROC.EQ.1 )THEN
            IFLDOUT=1
          ENDIF
          IFLDOUT=MAX(IFLDOUT,1)
        ENDIF

        DO JFLOOP=1,IFIELDST,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

          DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)
            IGRIBCD = IGRIBU(JF)
            ILEVEL  = ILEVELU(JF)
            IF(LMESSP) THEN
              IPCT=1
              DO JSTGLO=1,NGPTOT,NPROMA
                IST=1
                IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
                CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &           GPUABUF,NLENGUB,NSTAGUB(IPCT),JSTGLO,LIOGPUA,
     &           IST,IEND,NPCKFGU,NEXPBGU,ZGP)

                DO J=JSTGLO,JSTGLO+IEND-IST
                  ZREAL(J) = ZGP(J-JSTGLO+1,IFLDPTU(JF))
                ENDDO  
              ENDDO
            ELSE
              IBF = JF
              IEF = JF
              INF = 1
              CALL EXTGPF(INF,NFGPUA,NIOGPUA,1,1,LIOGPUA,
     &                    GPUABUF,NLENGUB,NSTAGUB,IFLDPTU,IBF,
     &                    NPCKFGU,NEXPBGU,ZREAL)
            ENDIF       

            CALL OSNDGPF(ZREAL,IGRIBCD,ILEVEL,ISENDU(JF))

          ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

          DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)

            IF( ISENDU(JF).EQ.MYPROC )THEN

              IGRIBCD = IGRIBU (JF)
              ILEVEL  = ILEVELU(JF)

              CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,ILEVEL)

!*       5.3   WRITE FIELDS

              CALL MODNSEC(IGRIBCD,ILEVEL,'GG','ML',ZFPDAT)
              CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &          ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

              IF (IERR.GT.0) THEN
                WRITE(NULERR,'(A,I3)')
     &           ' RETURN CODE FOR GRIBEX ',IERR
                CALL ABOR1(' PB IN WRMLPPG (GRIBEX 2) ') 
              ENDIF
              IF(NOUTTYPE.EQ.2) THEN
                WRITE(CLPAR,'(I3.3)') NSEC1(6)
                ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                WRITE(CLEVEL,'(I4.4)') ILEVEL
                ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                IF(ISTAT.NE.0) THEN
                  WRITE(NULERR,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                  CALL ABOR1('WRMLPPG 5.3')
                ENDIF   
              ELSE
                CALL PPBUFFER(CLFNGG,IGRIG,IWORD)
              ENDIF
            ENDIF

          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPG: GGU ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF

        ENDDO

      ENDIF

      IF (LMESSP.AND.(LGPUA.OR.LLWRSURF)) THEN
        IF (ALLOCATED(ZGP)) DEALLOCATE(ZGP)
      ENDIF

!     ---------------------------------------------------------------

      RETURN
      END SUBROUTINE WRMLPPG
