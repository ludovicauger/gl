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
!     ------------------------------------------------------------------

      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMP    , ONLY : NPRCIDS  ,LSPLITOUT,MYPROC   ,MYSETB   ,
     &            NSTROUT  ,NFLDOUT  ,NPROCM   ,NUMLL    ,NPTRLL   ,
     &            NBSETLEV ,NBSETSP  ,NCOMBFLEN
      USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NPROC    ,NPROCA   ,
     &            LFDBOP   ,LIOGAUX  ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NPROMA   ,
     &            NFGPUA   ,NG2D1    ,NSMAX    ,NSPEC2G  ,NSPEC2   ,
     &            LGPUA    ,LGPQ     ,LGPL     ,LGPI     ,LGPA     ,
     &            LSPQ     ,NFPAUXB
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPSP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPP ,NSEC3    ,
     &            NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NTOTENS  ,
     &            NENSFNB  ,NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBW    ,
     &            NGRBVO   ,NGRBD    ,NGRBR    ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC
      USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNPL    ,LINC     ,
     &            NFDBREF  ,NLPATH
      USE YOMPPC   , ONLY : M3DSPP   ,MPLEV    ,M3DGGP   ,NO3DSP   ,
     &            NOPLEV   ,NO3DGGP  ,LMSLP
      USE YOMPPW   , ONLY : NG3D1P
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT   ,NGPTOTG
      USE YOMIOS   , ONLY : NIOGAUX  ,NPCKFGX  ,NEXPBGX
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF  ,NSTAAUXB
      USE YOMCST   , ONLY : RDAY

      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*210,CLFLNAM*30
      CHARACTER CLFNGG*30,CLR1*5,CLR2*4
      CHARACTER CLDATE*6,CLTIME*2,CLENSFNB*3,CLSTEP*4,CLPAR*3,CLEVEL*4
      CHARACTER*1 CLMODE
      CHARACTER*9 CLXTRA
      REAL ZFPDAT(NSPEC2G)
      REAL ZFPDAT1(NSPEC2G)
      REAL ZREAL(NDLON*(NDGL+2))
      REAL ZBUF (NDLON*(NDGL+2))
      INTEGER IGRIB(NSPEC2G),IGRIG(NDLON*NDGL)
      INTEGER ILMO(12)
      INTEGER IFLDPTU(NFGPUA),IGRIBU(NFGPUA),ILEVELU(NFGPUA)
      INTEGER ISENDU(NFGPUA)
      INTEGER IGRIBIOSH(5,NG3D1P*NFLEVG+NG2D1)
      INTEGER IFNLEN
#include "fcttim.h"

      INTERFACE
#include "extgpf.h"
      END INTERFACE            

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      IF( LSPLITOUT )THEN
        ISTROUT = NSTROUT
        ISTROUT = MIN(NSTROUT,NPROC)
        IF( ISTROUT.EQ.0 )THEN
          ISTROUT = NPROC
        ENDIF
      ELSE
        ISTROUT=1
      ENDIF
      CLMODE = 'w'

      ISEC  = NSTEP*TSTEP
      IHOUR = ISEC/3600
      IMIN  = (ISEC-IHOUR*3600)/60
      IDAY  = IHOUR/24
      ILENF = NSPEC2G
      ILENG = NDLON*NDGL

!*       1.1 PREPARE FDB      

      IF(LFDBOP) THEN
        IF(NTOTENS.GT.0) THEN
          ISTAT = ISETVALFDB(NFDBREF,'stream','enfo')
          WRITE(CLENSFNB,'(I3.3)') NENSFNB
          ISTAT = ISETVALFDB(NFDBREF,'ensemble',CLENSFNB)
        ENDIF   

        IF(CTYPE.EQ.'fg') THEN
          IDD = NDD(NINDAT)
          IMM = NMM(NINDAT)
          IYYYY = NCCAA(NINDAT)
          IHOUR1 = MOD(IHOUR+NCTH(NSSSSS),24)
          IF(IHOUR+NCTH(NSSSSS).GE.24) THEN
            CALL UPDCAL(IDD,IMM,IYYYY,1,ID1,IM1,IYYYY1,ILMO,NULOUT)
          ELSE
            ID1 = IDD
            IM1 = IMM
            IYYYY1 = IYYYY
          ENDIF
          IY1 = MOD(IYYYY1,100)
          IYYMMD = ID1+100*IM1+10000*IY1
          WRITE(CLDATE,'(I6.6)') IYYMMD
          ISTAT = ISETVALFDB(NFDBREF,'date',CLDATE)
          WRITE(CLTIME,'(I2.2)') IHOUR1
          ISTAT = ISETVALFDB(NFDBREF,'time',CLTIME)
        ENDIF
        WRITE(CLSTEP,'(I4.4)') IHOUR
        ISTAT = ISETVALFDB(NFDBREF,'step',CLSTEP)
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
        IF(M3DSPP(J).EQ.NGRBZ ) LLGEOP = .TRUE.
        IF(M3DSPP(J).EQ.NGRBT ) LLTEMP = .TRUE.
        IF(M3DSPP(J).EQ.NGRBQ ) LLSHUM = .TRUE.
        IF(M3DSPP(J).EQ.NGRBW ) LLVWND = .TRUE.
        IF(M3DSPP(J).EQ.NGRBVO) LLVOR  = .TRUE.
        IF(M3DSPP(J).EQ.NGRBD ) LLDIV  = .TRUE.
        IF(M3DSPP(J).EQ.NGRBR ) LLRHUM = .TRUE.
      ENDDO  
      IF(LLSHUM.AND..NOT.LSPQ) THEN
        CALL ABOR1('WRPLPPG: LLSHUM=.TRUE.,LSPQ=.FALSE.')
      ENDIF   

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON PRESSURE LEVELS.
!              ---------------------------------------

      IF(LFDBOP) THEN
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
        IGRIBIOSH(5,J) = MOD(J-1,ISTROUT)+1
      ENDDO

      IF(.NOT.LFDBOP .AND. ISHMAX.GT.0 )THEN
        CLFNSH = CFNPL
        IF (NSTEP.LT.0) THEN
          CLFNSH(10:10) = '-'
          IINC = ABS(NSTEP)
        ELSEIF (NCONF/100.EQ.1) THEN
          IMTS = NINT(REAL(NSTEP)*TSTEP/60.)
          IINC = (IMTS/60)*100+MOD(IMTS,60)
        ELSEIF (LINC) THEN
          IINC = NINT(REAL(NSTEP)*TSTEP/3600.)
        ELSE
          IINC = NSTEP
        ENDIF
!       WRITE(CLFNSH(7:9),'(I3.3)') NSIM4D
!       WRITE(CLFNSH(11:14),'(I4.4)') IINC
        CLFNSH(1:NLPATH+4) = CFNSH(1:NLPATH+4)
        CLFNSH(4:5) = 'PL'
        WRITE(CLFNSH(NLPATH+5:),'(''+'',I6.6)') IINC
        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
          CALL PBOPEN(IUSH,CLFNSH,CLMODE,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRPLPP: SH ERROR ON PBOPEN.1 CALL')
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

!    Fill send buffer

          IF( IBSET.EQ.MYSETB )THEN
            IF    ( IPARAM.EQ.NGRBZ )THEN

!     GEOPOTENTIAL.

              DO J=1,NSPEC2
                ZFPDAT1(J)=SPAUX(ILOCLV,J,1)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBT )THEN

!     TEMPERATURE.

              DO J=1,NSPEC2
                ZFPDAT1(J)=SPT(ILOCLV,J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBQ )THEN

!     SPECIFIC HUMIDITY.

              DO J=1,NSPEC2
                ZFPDAT1(J)=SPQ(ILOCLV,J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBW )THEN

!     VERTICAL VELOCITY.

              DO J=1,NSPEC2
                ZFPDAT1(J)=SPAUX(ILOCLV,J,3)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBVO )THEN

!     VORTICITY.
              DO J=1,NSPEC2
                ZFPDAT1(J)=SPVOR(ILOCLV,J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBD )THEN

!     DIVERGENCE.

              DO J=1,NSPEC2
                ZFPDAT1(J)=SPDIV(ILOCLV,J)
              ENDDO
            ELSEIF( IPARAM.EQ.NGRBR )THEN

!     RELATIVE HUMIDITY.

              ZFAC=100.
              DO J=1,NSPEC2
                ZFPDAT1(J)=SPAUX(ILOCLV,J,2)*ZFAC
              ENDDO
            ELSEIF( IPARAM.EQ.151 )THEN

!     SEA PRESSURE.

              DO J=1,NSPEC2
                ZFPDAT1(J)=SPSP(J)
              ENDDO
            ELSE
              CALL ABOR1(' WRPLPP: SH INVALID IPARAM ')
            ENDIF

!     Send data 

            IF( NSPEC2.GT.0 .AND. NPROC.GT.1 )THEN
              ISND = IGRIBIOSH(5,JF)
              ITAG = MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+MYPROC
              CALL MPE_SEND(ZFPDAT1,NSPEC2,MREALT,NPRCIDS(ISND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' WRPLPPG : SH ERROR IN MPE_SEND')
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

!     Open file

            IF(.NOT.LFDBOP) THEN
              IF( LSPLITOUT )THEN
                IFNLEN=INDEX(CLFNSH,' ')-1
                WRITE(CLXTRA,'(A,I3.3,A,I4.4)')
     &            '.',IPARAM,'.',MPLEV(ILEVEL)/100
                CLFLNAM=CLFNSH(1:IFNLEN)//CLXTRA
                CALL PBOPEN(IUSH,CLFLNAM,CLMODE,IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1(' WRPLPP: SH ERROR ON PBOPEN.2 CALL')
                ENDIF
              ENDIF
            ENDIF

!      receive spectral field

            DO JA=1,NPROCA
              ILEN = NPOSSP(JA+1)-NPOSSP(JA)
              IF( ILEN.GT.0 .AND. NPROC.GT.1 )THEN
                IRCV = (IBSET-1) * NPROCA + JA
                ITAG = MTAGDISTSP+(IPARAM*NFLEVG+ILEVEL)*NPROC+IRCV
                CALL MPE_RECV(ZFPDAT1(NPOSSP(JA)),ILEN,MREALT,
     &                        NPRCIDS(IRCV),ITAG,0,0,
     &                        0,ILENR,ISENDER,ITAGR,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' WRPLPP : SH ERROR IN MPE_RECV')
                ENDIF
              ENDIF
            ENDDO
!     reorder spectral field into required grib format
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
                IF(JM.GT.0) THEN
                  ZFPDAT(II) = ZFPDAT1(ISP)
                ELSE
                  ZFPDAT(II) = 0.
                ENDIF
              ENDDO
            ENDDO
!     output
            CALL MODNSEC(IPARAM,ILEVEL,'SH','PL',ZFPDAT)
            CALL GRIBEX(NSEC0,NSEC1,NSEC2SPP,RSEC2,NSEC3,RSEC3,NSEC4,
     &                  ZFPDAT,ILENF,IGRIB,ILENF,IWORD,'C',IERR)
            IF(LFDBOP) THEN
              WRITE(CLPAR,'(I3.3)') NSEC1(6)
              ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
              WRITE(CLEVEL,'(I4.4)') NSEC1(8)
              ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
              ISTAT = IWRITEFDB(NFDBREF,IGRIB,IWORD)
              IF(ISTAT.NE.0) THEN
                WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                CALL ABOR1('WRPLPPG :CALLS IWRITEFDB')
              ENDIF   
            ELSE
              CALL PBWRITE(IUSH,IGRIB,IWORD*NINTLEN,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' WRPLPPG: SH ERROR ON PBWRITE CALL')
              ENDIF
              IF( LSPLITOUT )THEN
                CALL PBCLOSE(IUSH,IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1(' WRPLPPG: SH ERROR ON PBCLOSE.1 CALL')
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
            CALL ABOR1(' WRPLPPG: SH ERROR IN MPE_BARRIER')
          ENDIF
        ENDIF

      ENDDO

      IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. ISHMAX.GT.0 )THEN
        CALL PBCLOSE(IUSH,IERR)
        IF( IERR.NE.0 )THEN
          CALL ABOR1(' WRPLPPG: SH ERROR ON PBCLOSE.2 CALL')
        ENDIF
      ENDIF

!      -----------------------------------------------------------

!*       3.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

      IF( LSPLITOUT )THEN
        CLMODE = 'w'
      ELSE
        CLMODE = 'a'
      ENDIF

      IF (LGPUA) THEN
        IF(LFDBOP) THEN
          ISTAT = ISETVALFDB(NFDBREF,'repr','gg')
          ISTAT = ISETVALFDB(NFDBREF,'levt','p')
        ENDIF


!*       3.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

        IF(LMESSP) THEN
          IFPT = 1
        ELSE
          IFPT = NLOEN(1)+1
        ENDIF  

        IPTQ  = -99999
        IPTL  = -99999
        IPTI  = -99999
        IPTA  = -99999
        IPT = 1
        IF (LGPQ) THEN
          IPTQ = IPT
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
          IF    (ICODE.EQ.NGRBQ   ) THEN
            IPT = IPTQ-1
          ELSEIF(ICODE.EQ.NGRBCLWC) THEN
            IPT = IPTL-1
          ELSEIF(ICODE.EQ.NGRBCIWC) THEN
            IPT = IPTI-1
          ELSEIF(ICODE.EQ.NGRBCC  ) THEN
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
          ISENDU(J) = MOD(J-1,ISTROUT)+1
        ENDDO

        IF(.NOT.LFDBOP .AND. IFIELDST.GT.0 ) THEN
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
          IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 )THEN
            CALL PBOPEN(IUGG,CLFNGG,CLMODE,IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' WRPLPPG: GG ERROR ON PBOPEN.1 CALL')
            ENDIF
          ENDIF
        ENDIF

        IF( LSPLITOUT )THEN
          IF( NFLDOUT.EQ.0 )THEN
            IFLDOUT = IFIELDST
          ELSE
            IFLDOUT = MIN(NFLDOUT,IFIELDST)
          ENDIF
          IFLDOUT=MAX(1,MIN(IFLDOUT,(NCOMBFLEN*NPROC)/NGPTOTG))
          IF( NPROC.EQ.1 )THEN
            IFLDOUT = 1
          ENDIF
        ELSE
          IFLDOUT = 1
        ENDIF

        DO JFLOOP=1,IFIELDST,IFLDOUT

! Send my part of each of the grid point fields to the respective
! output processor

          DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)
            IGRIBCD = IGRIBU(JF)
            ILEVEL  = ILEVELU(JF)
            IF(LMESSP) THEN
              II=0
              DO IST=1,NGPTOT,IJUMP
                IEND  = MIN(IST+IJUMP-1,NGPTOT)
                ISKIP = IEND-IST+1
                DO J=IST,IEND
                  ZREAL(J) = 
     &             GAUXBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
                ENDDO  
                II = II+NFPAUXB
              ENDDO
            ELSE
              IBF = JF
              IEF = JF
              INF = 1
              CALL EXTGPF(INF,NFPAUXB,NIOGAUX,1,1,LIOGAUX,
     &                    GAUXBUF,NLENAUXB,NSTAAUXB,IFLDPTU,IBF,
     &                    NPCKFGX,NEXPBGX,ZREAL)
            ENDIF       

            CALL OSNDGPF(ZREAL,IGRIBCD,ILEVEL,ISENDU(JF))

          ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

          DO JF=JFLOOP,MIN(IFIELDST,JFLOOP+IFLDOUT-1)

            IF( ISENDU(JF).EQ.MYPROC )THEN

              IGRIBCD = IGRIBU (JF)
              ILEVEL  = ILEVELU(JF)

              IF(.NOT.LFDBOP) THEN
                IF( LSPLITOUT )THEN
                  IFNLEN=INDEX(CLFNGG,' ')-1
                  WRITE(CLXTRA,'(A,I3.3,A,I4.4)')
     &              '.',IGRIBCD,'.',MPLEV(ILEVEL)/100
                  CLFLNAM=CLFNGG(1:IFNLEN)//CLXTRA
                  CALL PBOPEN(IUGG,CLFLNAM,CLMODE,IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1(' WRPLPPG: GG ERROR ON PBOPEN.2 CALL')
                  ENDIF
                ENDIF
              ENDIF

              CALL ORCVGPF(ZBUF,ZREAL,IGRIBCD,ILEVEL)

!*       5.3   WRITE FIELDS

              CALL MODNSEC(IGRIBCD,ILEVEL,'GG','PL',ZFPDAT)
              CALL GRIBEX(NSEC0,NSEC1,NSEC2GG,RSEC2,NSEC3,RSEC3,NSEC4,
     &          ZBUF,ILENG,IGRIG,ILENG,IWORD,'C',IERR)

              IF (IERR.GT.0) THEN
                WRITE(NULOUT,'(A,I3)')
     &           ' RETURN CODE FOR GRIBEX ',IERR
                CALL ABOR1(' PB IN WRPLPPG (GRIBEX) ') 
              ENDIF
              IF(LFDBOP) THEN
                WRITE(CLPAR,'(I3.3)') NSEC1(6)
                ISTAT = ISETVALFDB(NFDBREF,'parameter',CLPAR)
                WRITE(CLEVEL,'(I4.4)')  NSEC1(8)
                ISTAT = ISETVALFDB(NFDBREF,'level',CLEVEL)
                ISTAT = IWRITEFDB(NFDBREF,IGRIG,IWORD)
                IF(ISTAT.NE.0) THEN
                  WRITE(NULOUT,'(A,I4)') ' IWRITEFDB RETURNS ',ISTAT
                  CALL ABOR1('WRPLPPG 5.3')
                ENDIF   
              ELSE
                CALL PBWRITE(IUGG,IGRIG,IWORD*NINTLEN,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' WRPLPPG: GGU ERROR ON PBWRITE CALL')
                ENDIF
                IF( LSPLITOUT )THEN
                  CALL PBCLOSE(IUGG,IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1(' WRPLPPG: GGU ERROR ON PBCLOSE.1 CALL')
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
              CALL ABOR1(' WRPLPPG: GGU ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF

        ENDDO

        IF( .NOT.LSPLITOUT .AND. MYPROC.EQ.1 .AND. IFIELDST.GT.0 )THEN
          CALL PBCLOSE(IUGG,IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' WRPLPPG: GGU ERROR ON PBCLOSE.2 CALL')
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRPLPPG
