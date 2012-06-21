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
!     ------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITOUT,MYPROC   ,MYSETB   ,
     &            NSTROUT  ,NFLDOUT  ,NPROCM   ,NUMLL    ,NPTRLL   ,
     &            NBSETLEV ,NCOMBFLEN
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NSTOP    ,NPROC    ,
     &            NPROCA   ,LFDBOP   ,LIOGPP   ,LSPRT    ,LOBSC1   ,
     &            LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NPROMA   ,
     &            NFGPUA   ,NSMAX    ,NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D
      USE YOMDPHY  , ONLY : NGP
      USE YOMSP    , ONLY : SPAUX
      USE YOMDYN   , ONLY : TSTEP
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNRF    ,CFNAN    ,
     &            CFNGR    ,CFNIN    ,CFNDEP   ,CFNBGV   ,CFNCGL   ,
     &            LINC     ,NFDBREF  ,NLPATH
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT   ,NGPTOTG
      USE YOMVAR   , ONLY : NSIM4D   ,MCGLVEC  ,MBGVEC   ,LTRREF   ,
     &            LMADIA   ,LTWANA   ,LTWGRA   ,LTWINC   ,LTWBGV   ,
     &            LTWCGL
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : NFLDPTP  ,NFLDGB   ,NMAXGCOD
      USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,
     &            NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NLOCGRB  ,
     &            NTOTENS  ,NENSFNB  ,NJDIAG   ,NJITER   ,NGRBBV   ,
     &            NGRBT    ,NGRBW    ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,
     &            NGRBCP   ,NGRBSF   ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,
     &            NGRBE    ,NGRBSWL3 ,NGRBSRC  ,NGRBRO   ,NGRBSWL4 ,
     &            NGRBCSF  ,NGRBLSF  ,NGRBFSR
      USE YOMCST   , ONLY : RDAY     ,RG
      USE YOMPPC   , ONLY : M3DSPM   ,M2DGGPL  ,MGGLEV   ,M3DGGEX  ,
     &            NO2DGG   ,NO3DSPM  ,NO2DGGL  ,NOGGLEV  ,NO3DGGEX ,
     &            LRSUP

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFNRF*30,CLFANA*30,CLHER*30,CLR1*5,CLR2*4
      CHARACTER CLFBGV*30
      CHARACTER CLFCGL*30
      CHARACTER CLFNGG*30
      CHARACTER CLASS*16,CLFLNAM*30
      CHARACTER CLFGRA*30
      CHARACTER CLFINC*30
      CHARACTER CLFDEP*20
      CHARACTER CLINC*4
      CHARACTER CLBL0*8,CLDATA*1,CLSTEP*4,CLPAR*3,CLEVEL*4
      CHARACTER CLDATE*6,CLTIME*2,CLENSFNB*3
      CHARACTER CLSENSJ*1,CLSENSI*2
      CHARACTER*1 CLMODE
      CHARACTER*7 CLSHXTRA
      CHARACTER*4 CLGGXTRA
      CHARACTER*7 CLEXXTRA
      REAL ZFPDAT(NSPEC2G)
      REAL ZFPDAT1(NSPEC2G)
      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZBUF (NDLON*(NDGL+2))
      INTEGER IGRIB(NSPEC2G),IGRIG(NDLON*NDGL)
      INTEGER ILMO(12),IFLDPT(NGP)
      INTEGER IFLDGB(NGP),IFLDLV(NGP)
      INTEGER IFLDPTU(NFGPUA),IGRIBU(NFGPUA),ILEVELU(NFGPUA)
      INTEGER ISENDU(NFGPUA)
      INTEGER IBLO1(18),IDDR(30)
      INTEGER IGRIBIOGG(2,NO2DGG+1)
      INTEGER IGRIBIOEX(2,NGP)
      INTEGER IGRIBIOSH(5,NS3D*NFLEVG+NS2D)
#include "fcttim.h"

      INTERFACE
#include "extgpf.h"
      END INTERFACE            

!     ------------------------------------------------------------------


!*       1.    PREPARATIONS.
!              --------------

      IF( LSPLITOUT )THEN
        CLMODE = 'w'
        ISTROUT = NSTROUT
        ISTROUT = MIN(NSTROUT,NPROC)
        IF( ISTROUT.EQ.0 )THEN
          ISTROUT = NPROC
        ENDIF
      ELSE
        CLMODE = 'a'
        ISTROUT=1
      ENDIF

      ISEC  = NSTEP*TSTEP
      IHOUR = ISEC/3600
      IMIN  = (ISEC-IHOUR*3600)/60
      IDAY  = IHOUR/24
      ILENF = NSPEC2G
      ILENG = NDLON*NDGL

!*       1.1   PREPARE FDB

      IF(LFDBOP) THEN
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
          IY1    = MOD(IYYYY1,100)
          IYYMMD = ID1+100*IM1+10000*IY1
          WRITE(CLDATE,'(I6.6)') IYYMMD
          ISTAT = ISETVALFDB(NFDBREF,'date',CLDATE)
          WRITE(CLTIME,'(I2.2)') IHOUR1
          ISTAT = ISETVALFDB(NFDBREF,'time',CLTIME)
        ENDIF   
        WRITE(CLSTEP,'(I4.4)') IHOUR
        ISTAT = ISETVALFDB(NFDBREF,'step',CLSTEP)
      ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON MODEL LEVELS.
!              ------------------------------------

      IF(LFDBOP.AND.NO3DSPM.NE.0) THEN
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

!     VERTICAL VORTICITY.

        IGRIBCD = NGRBW
        IF(ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD).LE.NO3DSPM) THEN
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
        IF(LSPRT.AND.ISRCHEQ(NO3DSPM,M3DSPM,1,IGRIBCD).LE.NO3DSPM) THEN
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
          IGRIBIOSH(5,J) = MOD(J-1,ISTROUT)+1
        ENDDO

        IF(.NOT.LFDBOP .AND. ISHMAX.GT.0 )THEN      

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

          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
            CALL PBOPEN(IUSH,CLFNSH,CLMODE,IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPLG: SH ERROR ON PBOPEN.1 CALL')
            ENDIF
          ENDIF

        ENDIF


! For each of the spectral fields contained in my processor, send them
! to the respective output processor

        ILEVLC = NUMLL(MYSETB)

        IF( LSPLITOUT )THEN
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = ISHMAX
          ELSE
            IFLDOUT = MIN(NFLDOUT,ISHMAX)
          ENDIF
          IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN*NPROC)/NSPEC2G))
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ELSE
          IFLDOUT = 1
        ENDIF

        DO JFLOOP=1,ISHMAX,IFLDOUT

          DO JF=JFLOOP,MIN(ISHMAX,JFLOOP+IFLDOUT-1)

            IPARAM = IGRIBIOSH(1,JF)
            ILEVEL = IGRIBIOSH(2,JF)
            IBSET  = IGRIBIOSH(3,JF)
            ILOCLV = IGRIBIOSH(4,JF)

            IF( IBSET.EQ.MYSETB )THEN
              IF    ( IPARAM.EQ.NGRBW )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPAUX(ILOCLV,J,1)
                ENDDO
              ELSEIF( IPARAM.EQ.NGRBT )THEN
                DO J=1,NSPEC2
                  ZFPDAT1(J) = SPAUX(ILOCLV,J,2)
                ENDDO
              ELSE
                CALL ABOR1(' WRMLPPLG: SH INVALID IPARAM ')
              ENDIF
              IF( NSPEC2.GT.0 )THEN
                ISND = IGRIBIOSH(5,JF)
                ITAG = MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
                IF( NPROC.GT.1 )THEN
                  CALL MPE_SEND(ZFPDAT1,NSPEC2,MREALT,NPRCIDS(ISND),
     &                          ITAG,0,0,0,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' WRMLPPLG : SH ERROR IN MPE_SEND')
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
              IF(.NOT.LFDBOP) THEN      

!      Open output file

                IF( LSPLITOUT )THEN
                  IFNLEN=INDEX(CLFNSH,' ')-1
                  WRITE(CLSHXTRA,'(A,I3.3,A,I2.2)')
     &              '.',IPARAM,'.',ILEVEL
                  CLFLNAM=CLFNSH(1:IFNLEN)//CLSHXTRA
                  CALL PBOPEN(IUSH,CLFLNAM,CLMODE,IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1(' WRMLPPLG: SH ERROR ON PBOPEN.2 CALL')
                  ENDIF
                ENDIF
              ENDIF

!      Receive spectral field

              DO JA=1,NPROCA
                ILEN = NPOSSP(JA+1)-NPOSSP(JA)
                IF( ILEN.GT.0 )THEN
                  IRCV = (IBSET-1) * NPROCA + JA
                  ITAG = MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+IRCV
                  IF( NPROC.GT.1 )THEN
                    CALL MPE_RECV(ZFPDAT1(NPOSSP(JA)),ILEN,MREALT,
     &                            NPRCIDS(IRCV),ITAG,0,0,
     &                            0,ILENR,ISENDER,ITAGR,IERR)
                    IF( IERR.LT.0 )THEN
                      CALL ABOR1(' WRMLPPLG : SH ERROR IN MPE_RECV')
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
                WRITE(NULOUT,'(A,I3)')
     &           ' RETURN CODE FOR GRIBEX ',IERR
                CALL ABOR1(' PB IN WRMLPPLG (GRIBEX) ') 
              ENDIF
              IF(LFDBOP) THEN
                WRITE(CLPAR,'(I3.3)') NSEC1(6)
                ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                WRITE(CLEVEL,'(I4.4)') NSEC1(8)
                ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
                IF(ISTAT.NE.0) THEN
                  WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                  CALL ABOR1('WRMLPPLG: WRITEFDB')
                ENDIF   
              ELSE
                CALL PBWRITE(IUSH,IGRIB,IWORD*NINTLEN,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' WRMLPPLG: SH ERROR ON PBWRITE CALL')
                ENDIF
                IF( LSPLITOUT )THEN
                  CALL PBCLOSE(IUSH,IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1(' WRMLPPLG: SH ERROR ON PBCLOSE.1 CALL')
                  ENDIF
                ENDIF
              ENDIF

            ENDIF

          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPLG: SH ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
        ENDDO

        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
          CALL PBCLOSE(IUSH,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRMLPPLG: SH ERROR ON PBCLOSE.2 CALL')
          ENDIF
        ENDIF

      ENDIF  


!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

      IF ( .NOT.(LTWBGV.OR.LTWCGL) .AND.
     &     (LRSUP.AND.(LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.
     &      NCONF.EQ.151.OR.NCONF.EQ.131.OR.NCONF.EQ.101) ) THEN

        IF(LFDBOP) THEN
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
        DO JCODE=1,NO2DGGL
          ICODE = M2DGGPL(JCODE)
          IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,ICODE)
          IF(IPOS.LE.INUMFLD) THEN
            IPT = IPT+1
            IFLDPT(IPT) = NFLDPTP(IPOS)
            IFLDGB(IPT) = ICODE
            IGGMAX = IGGMAX+1
            IGRIBIOGG(1,IGGMAX) = ICODE
          ELSE
            IF(ICODE.NE.NGRBBV) THEN
              WRITE(NULOUT,'(A,I4,A)') ' WRMLPPLG - GRIB CODE ',ICODE,
     &                                 ' NOT FOUND '
            ENDIF
          ENDIF
        ENDDO


! Now determine which nodes will be responsible for performing output
! using a simple modulo function

        DO J=1,IGGMAX
          IGRIBIOGG(2,J) = MOD(J-1,ISTROUT)+1
        ENDDO

        IJUMP = MIN(NGPTOT,NPROMA)

        IF(.NOT.LFDBOP .AND. IGGMAX.GT.0 ) THEN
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
          IF( .NOT.LSPLITOUT )THEN
            CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPLG: GG ERROR ON PBOPEN.1 CALL')
            ENDIF
          ENDIF
        ENDIF

        IF( LSPLITOUT )THEN
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = IGGMAX
          ELSE
            IFLDOUT = MIN(NFLDOUT,IGGMAX)
          ENDIF
          IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN*NPROC)/NGPTOTG))
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ELSE
          IFLDOUT = 1
        ENDIF


        DO JFLOOP=1,IGGMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

          DO JF=JFLOOP,MIN(IGGMAX,JFLOOP+IFLDOUT-1)
            IGRIBCD = IGRIBIOGG(1,JF)
            IF(LMESSP) THEN
              II=0
              DO IST=1,NGPTOT,IJUMP
                IEND  = MIN(IST+IJUMP-1,NGPTOT)
                ISKIP = IEND-IST+1
                DO J=IST,IEND
                  ZREAL(J) = 
     &             GPPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
                ENDDO  
                II = II+NGP
              ENDDO
            ELSE
              IBF = JF
              IEF = JF
              INF = 1
              CALL EXTGPF(INF,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &               GPPBUF,NLENGPPB,NSTAGPPB,IFLDPT,IBF,
     &               NPCKFGP,NEXPBGP,ZREAL)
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

              IF(.NOT.LFDBOP) THEN
                IF( LSPLITOUT )THEN
                  IFNLEN=INDEX(CLFNGG,' ')-1
                  WRITE(CLGGXTRA,'(A,I3.3)') '.',IGRIBCD
                  CLFLNAM=CLFNGG(1:IFNLEN)//CLGGXTRA
                  CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1(' WRMLPPLG: GG ERROR ON PBOPEN.2 CALL')
                  ENDIF
                ENDIF
              ENDIF

              CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,0)

!*       4.3   WRITE SURFACE FIELDS

              CALL MODNSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
              CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &                    ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

              IF (IERR.GT.0) THEN
                WRITE(NULOUT,'(A,I3)')
     &           ' RETURN CODE FOR GRIBEX ',IERR
                CALL ABOR1(' PB IN WRMLPPLG (GRIBEX) ') 
              ENDIF
              IF(LFDBOP) THEN
                WRITE(CLPAR,'(I3.3)') NSEC1(6)
                ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                WRITE(CLEVEL,'(I4.4)') 0
                ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                IF(ISTAT.NE.0) THEN
                  WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                  CALL ABOR1('WRMLPPLG 4.3')
                ENDIF   
              ELSE
                CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' WRMLPPLG: GG ERROR ON PBWRITE CALL')
                ENDIF
                IF( LSPLITOUT )THEN
                  CALL PBCLOSE(IUGG,IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1(' WRMLPPLG: GG ERROR ON PBCLOSE.1 CALL')
                  ENDIF
                ENDIF
              ENDIF
            ENDIF

          ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPLG: GG ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF

        ENDDO

        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. IGGMAX.GT.0 )THEN
          CALL PBCLOSE(IUGG,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRMLPPLG: GG ERROR ON PBCLOSE.2 CALL')
          ENDIF
        ENDIF



!*       4.4   WRITE OUT BUDGET RECORD
        IF(ISRCHEQ(NO2DGGL,M2DGGPL,1,128).LE.NO2DGGL) THEN
          CALL WRBUDG
        ENDIF   



!*       4.5   COPY FROM NPROMA FORMAT TO FIELD FORMAT


        IF(NO3DGGEX.GT.0) THEN

          IF(LFDBOP) THEN
            ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
            ISTAT = ISETVALFDB(NFDBREF,'levt','m')
          ENDIF

          INUMFLD = NMAXGCOD
          IPT     = 0
          IEXMAX=0
          DO JCODE=1,NO3DGGEX
            ICODE = M3DGGEX(JCODE)
            IPOS  = ISRCHEQ(INUMFLD,NFLDGB,1,ICODE)
            IF(IPOS.LE.INUMFLD) THEN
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
              WRITE(NULOUT,'(A,I4,A)') ' WRMLPPLG - GRIB CODE ',ICODE,
     &                                 ' NOT FOUND '
            ENDIF
          ENDDO


! Now determine which nodes will be responsible for performing output
! using a simple modulo function

          DO J=1,IEXMAX
            IGRIBIOEX(2,J) = MOD(J-1,ISTROUT)+1
          ENDDO

          IJUMP = MIN(NGPTOT,NPROMA)

          IF(.NOT.LFDBOP .AND. IEXMAX.GT.0 ) THEN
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
            IF( .NOT.LSPLITOUT )THEN
              CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLPPLG: GGEX ERROR ON PBOPEN.1 ')
              ENDIF
            ENDIF
          ENDIF

          IF( LSPLITOUT )THEN
            IF( NFLDOUT.EQ.0 )THEN
              IFLDOUT = IEXMAX
            ELSE
              IFLDOUT = MIN(NFLDOUT,IEXMAX)
            ENDIF
            IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN*NPROC)/NGPTOTG))
            IF( NPROC.EQ.1 )THEN
              IFLDOUT = 1
            ENDIF
          ELSE
            IFLDOUT = 1
          ENDIF


          DO JFLOOP=1,IEXMAX,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

            DO JF=JFLOOP,MIN(IEXMAX,JFLOOP+IFLDOUT-1)
              IGRIBCD = IGRIBIOEX(1,JF)
              ILEV    = IFLDLV(JF)
              IF(LMESSP) THEN
                II=0
                DO IST=1,NGPTOT,IJUMP
                  IEND  = MIN(IST+IJUMP-1,NGPTOT)
                  ISKIP = IEND-IST+1
                  DO J=IST,IEND
                    ZREAL(J) = 
     &               GPPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
                  ENDDO  
                  II = II+NGP
                ENDDO
              ELSE
                IBF = JF
                IEF = JF
                INF = 1
                CALL EXTGPF(INF,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &                 GPPBUF,NLENGPPB,NSTAGPPB,IFLDPT,IBF,
     &                 NPCKFGP,NEXPBGP,ZREAL)
              ENDIF       

              CALL OSNDGPF(ZREAL,IGRIBCD,ILEV,IGRIBIOEX(2,JF))

            ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

            DO JF=JFLOOP,MIN(IEXMAX,JFLOOP+IFLDOUT-1)

              IF( IGRIBIOEX(2,JF).EQ.MYPROC )THEN

                IGRIBCD = IGRIBIOEX(1,JF)
                ILEV    = IFLDLV(JF)

                IF(.NOT.LFDBOP) THEN
                  IF( LSPLITOUT )THEN
                    IFNLEN=INDEX(CLFNGG,' ')-1
                    WRITE(CLEXXTRA,'(A,I3.3,A,I2.2)') '.',IGRIBCD,
     &                '.',ILEV
                    CLFLNAM=CLFNGG(1:IFNLEN)//CLEXXTRA
                    CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
                    IF( IERR.NE.0 )THEN
                      CALL ABOR1('WRMLPPLG:GGEX ERROR ON PBOPEN.2 ')
                    ENDIF
                  ENDIF
                ENDIF

                CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,ILEV)

!*       4.6   WRITE "UPPER AIR" GRID-POINT FIELDS

                CALL MODNSEC(IGRIBCD,ILEV,'GG','ML',ZFPDAT)
                CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &                      ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

                IF (IERR.GT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1(' PB IN WRMLPPLG (GRIBEX) ') 
                ENDIF
                IF(LFDBOP) THEN
                  WRITE(CLPAR,'(I3.3)') NSEC1(6)
                  ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                  WRITE(CLEVEL,'(I4.4)') NSEC1(8)
                  ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                  ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                  IF(ISTAT.NE.0) THEN
                    WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                    CALL ABOR1('WRMLPPLG 4.6')
                  ENDIF   
                ELSE
                  CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1(' WRMLPPLG: GGEX ERROR ON PBWRITE')
                  ENDIF
                  IF( LSPLITOUT )THEN
                    CALL PBCLOSE(IUGG,IERR)
                    IF( IERR.NE.0 )THEN
                      CALL ABOR1(' WRMLPPLG: GGEX ERROR ON PBCLOSE.1 ')
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF

            ENDDO

! Before going around again and sending more fields lets wait till
! all the processor are ready, in particular those that had to do
! output

            IF( NPROC.GT.1 )THEN
              CALL MPE_BARRIER(IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' WRMLPPLG: GGEX ERROR IN MPE_BARRIER')
              ENDIF
            ENDIF

          ENDDO

          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. IEXMAX.GT.0 )THEN
            CALL PBCLOSE(IUGG,IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRMLPPLG: GGEX ERROR ON PBCLOSE.2 ')
            ENDIF
          ENDIF

        ENDIF

      ENDIF  



!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE WRMLPPLG
