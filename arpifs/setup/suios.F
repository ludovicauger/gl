      SUBROUTINE SUIOS


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSUR   ,
     &            NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,
     &            NFGPUA   ,NGTC     ,NG2D9    ,NG3D9    ,NG3D5    ,
     &            NG3D1N   ,NFLILT0  ,NFLILT5  ,NSMAX    ,NSPOLEG  ,
     &            NCMAX    ,NXMAX    ,NLEI3    ,NLED1    ,NLED3    ,
     &            NFPGT1   ,NFPAUXB  ,NFPGT0B
      USE YOMDPHY  , ONLY : NGP      ,NGP5
      USE YOMCT0   , ONLY : CNMEXP   ,NCONF    ,NTASKS   ,NSTART   ,
     &            NSTOP    ,NPROCA   ,LCRAYPVP ,LMLTSK   ,LIOLPOL  ,
     &            LIOFOU1  ,LIOTMDT  ,LIODTND  ,LIOFOU15 ,LIOGPP   ,
     &            LIOGP5   ,LIOCFU   ,LIOXFU   ,LIOHOU   ,LIOPIN   ,
     &            LIOGPUA  ,LFPOS    ,LIOGAUX  ,LOBSC1   ,LMESSP   ,
     &            LIOSPEC  ,LIOSPBUF ,LIOSSU   ,LIOSCF   ,LIOSXF   ,
     &            LIOSUA
      USE YOMVAR   , ONLY : NITER    ,NMAXLAN  ,LAVCGL   ,LMPCGL   ,
     &            LVARLAN  ,LIOPCCGL ,LIOWKCGL ,LIOEVCGL
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMIOS   , ONLY : JPLWFIO  ,CIOLPOL  ,CIOFOU1  ,CIOTMDT  ,
     &            CIODTND  ,CIOFOU15 ,CIOGPUA  ,CIOGPP   ,CIOGP5   ,
     &            CIOCFU   ,CIOXFU   ,CIOGAUX  ,CIOSPRF  ,CIOTMRF  ,
     &            CIOSURF  ,CIOFURF  ,CIODDHRF ,CIOXURF  ,CFRCF    ,
     &            CIOSPH   ,CIOHOU   ,CIOPIN   ,CIOSPEC  ,CIOSPBUF ,
     &            CWKCGL   ,CEVCGL   ,CCPCCGL  ,CIOSSU   ,CIOSCF   ,
     &            CIOSXF   ,CIOSUA   ,CIOGUARF ,LTRACEIO ,NTABITB  ,
     &            NTABITD  ,NTABITB5 ,NTABITD5 ,NTABITP  ,NTABDTCA ,
     &            NTABDTCB ,NTABDTCC ,NTABDTCP ,NVBFITB  ,NVBFITD  ,
     &            NVBFITB5 ,NVBFITD5 ,NVBFITP  ,NVBFDTCA ,NVBFDTCB ,
     &            NVBFDTCC ,NVBFDTCP ,NIOLPOL  ,NBLIOLP  ,NIOBFLP  ,
     &            NLEI3D   ,NSPOLEGD ,NIOFOU1  ,NIOBFIT  ,NRECITB  ,
     &            NRECITD  ,NRECITP  ,NRECIT   ,NRECDTC  ,NBLFOU   ,
     &            NUBLITB  ,NUBLITD  ,NUBLITP  ,NBLIOIFB ,NBLIOIFD ,
     &            NBLIOIFP ,NIOFOU15 ,NIOBFIT5 ,NRECITB5 ,NRECITD5 ,
     &            NUBLITB5 ,NUBLITD5 ,NBLIOIF5 ,NBLIOIFB5,NBLIOIFD5,
     &            NIOBFIF5 ,NDSTRFOU5,NIOBFDT  ,NRECDTCA ,NRECDTCB ,
     &            NRECDTCC ,NRECDTCP ,NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,
     &            NUBLDTCP ,NBLIODFA ,NBLIODFB ,NBLIODFC ,NBLIODFP ,
     &            NIOBFF   ,NBLIOF   ,NDSTRFOU ,NBLMIO   ,NIOTMDT  ,
     &            NBLIOT9  ,NIOBFT9  ,NPCKFT9  ,NEXPBT9  ,NIOGPUA  ,
     &            NPCKFGU  ,NEXPBGU  ,NIODTND  ,NBLIOAT  ,NIOBFAT  ,
     &            NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,NEXPBGP  ,
     &            NIOGP5   ,NBLIOGP5 ,NIOBFGP5 ,NPCKFGP5 ,NEXPBGP5 ,
     &            NIOCFU   ,NBLIOCF  ,NIOBFCF  ,NPCKFCF  ,NEXPBCF  ,
     &            NIOXFU   ,NBLIOXF  ,NIOBFXF  ,NPCKFXF  ,NEXPBXF  ,
     &            NIOGAUX  ,NBLIOGX  ,NIOBFGX  ,NPCKFGX  ,NEXPBGX  ,
     &            NIOSPH   ,NBLIOSH  ,NIOBFSH  ,NIOHOU   ,NBLIOHO  ,
     &            NIOBFHO  ,NIOSPEC  ,NIOSPBUF ,NIOPIN   ,NBLIOPI  ,
     &            NIOBFPI  ,NIOTRFN  ,NIOLAFN  ,NWKCGL   ,NEVCGL   ,
     &            NPCCGL   ,NBLCGL   ,NNBCGL   ,NIOSSU   ,NIOSCF   ,
     &            NIOSXF   ,NIOSUA   ,NUBLITTC ,NUBLDTTC
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
      USE YOMXFU   , ONLY : NFDXFU   ,LXFU
      USE YOMNMIA  , ONLY : NITNMI   ,NVMODM   ,LRPIMP   ,LNOINI
      USE YOMCVA   , ONLY : NVADIM
      USE YOMMP    , ONLY : NPSP
      USE YOMIOP   , ONLY : CIOGP95  ,CIOGPS5  ,LIOTRPH  ,NIOGP95  ,
     &            NIOGPS5
      USE YOMSIMPHL, ONLY : LIOTRPS

#ifdef DOC

!**** *SUIOS* - ROUTINE TO SET UP FOR USING WORK FILES

!     Purpose.   TO SET UP COMMMON BLOCK YOMIOS WHICH CONTAINS   -
!     --------   PARAMETERS FOR USING THE MIO PACKAGE ON WORK
!                FILES. OPENS WORK FILES.

!**   Interface.
!     ----------
!        *CALL* *SUIOS*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : COMMON YOMIOS
!        --------------------

!     Method.
!     -------

!     Externals.      MIOOPEN - open workfile (MIO package)
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentaion of the MIO package

!     Author.
!     -------
!        Mats Hamrud   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-01-28
!        Modified : 92-09-30 R. El Khatib (restart on accumulated fluxes)
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified : 93-04-20 jN Thepaut (spectral trajectory file)
!        Modified : 93-05-25 M.Hamrud (FOU1 and FOU2 now with index)
!        Modified : 93-06-10 JN Thepaut(eigen values file)
!        Modified : 93-09-06 R. El Khatib (restart on instantaneous fluxes)
!        Modified : 93-07-05 M.Hamrud (DDH restart)
!        Modified : 93-11-18 M.Hamrud (Use only one Fourier file)
!        Modified : 94-03-03 R. El Khatib (Full-POS inplementation :
!                            configuration 'P' and I/O on GAUXBUF)
!        Modified : 94-03-22 J.-N. Thepaut/M.Hamrud (Work file for
!                   saving additional spectral arrays)
!        Modified : 94-04-07 M.Hamrud (work file for upper air grid-point)
!        Modified : 94-10-27 M.Hamrud (restart file for upper air grid-point)
!        Modified : 95-01-20 M.Fisher (eigenvectors and random vectors)
!        Modified : 95-09-20 M.Fisher (random vectors setup moved to SUOPH)
!        Modified : 96-01-26 J.F. Mahfouf (trajectory at t-dt)
!        Modified : 95-11-20 R. El Khatib (workfiles for safe-keeping gp fields
!                            before post-processing)
!        Modified SEPT 1996 by K. YESSAD:
!          - Spectral transforms for transmission coefficients.
!        Modified : 97-05-07          (work files for trajectory of physics
!                                      adjoint)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
#include "namios.h"
      CHARACTER*120 CLIOTR
      CHARACTER*120 CLIOLAN

!     ------------------------------------------------------------------

!*       1.    PARAMETERS UNDER USER CONTROL.
!              ------------------------------

!*       1.1   SET DEFAULT VALUES

!        1.1.1 Set implicit default values

      LTRACEIO = .FALSE.
      IF(NSMAX.LE.42) THEN
        NBLFOU = 4 *JPLWFIO
      ELSEIF(NSMAX.LE.63) THEN
        NBLFOU = 8 *JPLWFIO
      ELSE
        NBLFOU = 16*JPLWFIO
      ENDIF
      IF(LMLTSK.AND.NTASKS.GE.8) THEN
        NIOBFIT  = 3
        NIOBFDT  = 3
        NIOBFIT5 = 3
      ELSE
        NIOBFIT  = 2
        NIOBFDT  = 2
        NIOBFIT5 = 2
      ENDIF
      CLIOTR   = 'miotra'
      CLIOLAN  = 'miolan'
      CIOLPOL  = 'miolpol '
      CIOFOU1  = 'miofou1 '
      CIOFOU15 = 'miofou15'
      CIODTND  = 'miodtnd '
      CIOTMDT  = 'miotmdt '
      CIOGPUA  = 'miogpua '
      CIOGPP   = 'miogpp  '
      CIOGP5   = 'miogp5  '
      CIOGP95  = 'miogp95 '
      CIOGPS5  = 'miogps5 '
      CIOCFU   = 'miocfu  '
      CIOXFU   = 'mioxfu  '
      CIOGAUX  = 'miogaux '
      CFRCF    = 'rcf'
      CIOTMRF  = 'tmrf'
      CIOGUARF = 'guarf'
      CIOSPRF  = 'srf'
      CIOSURF  = 'surf'
      CIOFURF  = 'furf'
      CIOXURF  = 'xurf'
      CIODDHRF = 'ddhrf'
      CIOSPH   = 'miosph'
      CIOHOU   = 'miohou'
      CIOPIN   = 'miopin'
      CIOSPEC  = 'miospec'
      CIOSPBUF = 'miospbuf'
      CWKCGL   = 'cglwork '
      CEVCGL   = 'cglvecs '
      CCPCCGL  = 'cglpcm  '
      CIOSSU   = 'fpiossu'
      CIOSCF   = 'fpioscf'
      CIOSXF   = 'fpiosxf'
      CIOSUA   = 'fpiosua'

      NPCKFGP  = 1
      NEXPBGP  = 6
      NPCKFGP5 = 1
      NEXPBGP5 = 6
      NPCKFT9  = 1
      NEXPBT9  = 6
      NPCKFGU  = 1
      NEXPBGU  = 6
      NPCKFCF  = 1
      NEXPBCF  = 6
      NPCKFXF  = 1
      NEXPBXF  = 6
      NPCKFGX  = 1
      NEXPBGX  = 6

      IF (LAVCGL .OR. LMPCGL) THEN
        IF (LIOWKCGL .OR. LIOPCCGL .OR. LIOEVCGL) THEN
          NBLCGL = 512*(1+ (NVADIM-1)/512)
          NNBCGL = 2
        ELSE
          NBLCGL = NVADIM
          NNBCGL = 1
        ENDIF
      ELSE
        NBLCGL = 0
        NNBCGL = 0
      ENDIF

!        1.1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
        IF(LCRAYPVP) THEN
          IF(NCONF.EQ.1.AND.LOBSC1.AND.NSMAX.GE.106) THEN
            NPCKFT9 = 2
          ENDIF
          NPCKFGU = 2
          NPCKFGX = 2
        ENDIF
      ELSE
        CFRCF   = 'RFILE'//CNMEXP(1:4)
        CIOTMRF = 'RALTG'//CNMEXP(1:4)
        CIOSPRF = 'RSPEC'//CNMEXP(1:4)
        CIOSURF = 'RSURF'//CNMEXP(1:4)
        CIOFURF = 'RFLUX'//CNMEXP(1:4)
        CIOXURF = 'RXFLU'//CNMEXP(1:4)
      ENDIF


!*       1.2   READ NAMELIST.
      CALL POSNAM(NULNAM,'NAMIOS')
      READ(NULNAM,NAMIOS)

      WRITE(NULOUT,'('' SUIOS PRINTS '')')
      WRITE(NULOUT,'('' LTRACEIO= '',L2,'' NBLFOU= '',I6)')
     &      LTRACEIO,NBLFOU
      WRITE(NULOUT,'('' NPCKFGP = '',I2,'' NEXPBGP= '',I2,
     &               '' NPCKFT9 = '',I2,'' NEXPBT9= '',I2,
     &               '' NPCKFGU = '',I2,'' NEXPBGU= '',I2,
     &               '' NPCKFGP5= '',I2,'' NEXPBGP5='',I2)')
     &   NPCKFGP,NEXPBGP,NPCKFT9,NEXPBT9,NPCKFGU,NEXPBGU,
     &   NPCKFGP5,NEXPBGP5
      WRITE(NULOUT,'('' NPCKFCF = '',I2,'' NEXPBCF= '',I2,
     &               '' NPCKFXF = '',I2,'' NEXPBXF= '',I2,
     &               '' NPCKFGX = '',I2,'' NEXPBGX= '',I2)')
     &   NPCKFCF,NEXPBCF,NPCKFXF,NEXPBXF,NPCKFGX,NEXPBGX

!     ------------------------------------------------------------------

!*       2.    LEGENDRE POLONOMIALS.
!              ---------------------
      IF(LIOLPOL) THEN
        NBLIOLP  = ((NLED1*NLED3-1)/JPLWFIO+1)*JPLWFIO
        NIOBFLP  = NTASKS
        NLEI3D   = NLEI3
        NSPOLEGD = NSPOLEG
      ELSE
        NBLIOLP  = 1
        NIOBFLP  = 1
        IF (LMESSP) THEN
          NLEI3D   = (NLEI3-1)/NPROCA+1
          NSPOLEGD = NSPOLEG
        ELSE
          NLEI3D   = 1
          NSPOLEGD = 1
        ENDIF
      ENDIF
      IF(LIOLPOL) THEN
        WRITE(NULOUT,'('' LEGENDRE POLONOMIAL IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOLPOL= '',A,/'' NBLIOLP= '',I6,
     &   '' NIOBFLP= '',I6)') CIOLPOL,NBLIOLP,NIOBFLP
      ENDIF

!     ------------------------------------------------------------------


!*       3.    FOURIER WORKFILES.
!              ------------------

!*       3.1   FOURIER WORK FILE (INVERSE TRANSFORM)
      NUBLITB = 2*2*NFLEVL+NFLEVL*2*(NFTHER+NFPASS)+2*NPSP
      NUBLITD = 2*NFLILT0
      NUBLITP = 2*NFPGT0B
      NUBLITTC= 2*NGTC
      NRECITB = (NUBLITB*(NSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECITD = (NUBLITD*(NSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECITP = (NUBLITP*(NSMAX+1)+(NBLFOU-1))/NBLFOU

      IF(LIOFOU1) THEN
        ISTART = 0
        IW     = 0
        IDISP  = 0

        DO JM=0,NSMAX
          IW            = IW+NUBLITB
          IEND          = (IW-1)/NBLFOU
          NTABITB(1,JM) = ISTART+1
          NTABITB(2,JM) = IEND+1
          NTABITB(3,JM) = IDISP
          NTABITB(4,JM) = NUBLITB
          ISTART        = IW/NBLFOU
          IDISP         = MOD(IW,NBLFOU)
        ENDDO
        ISTART = 0
        IW     = 0
        IDISP  = 0

        DO JM=0,NSMAX
          IW            = IW+NUBLITD
          IEND          = (IW-1)/NBLFOU
          NTABITD(1,JM) = ISTART+1
          NTABITD(2,JM) = IEND+1
          NTABITD(3,JM) = IDISP
          NTABITD(4,JM) = NUBLITD
          ISTART        = IW/NBLFOU
          IDISP         = MOD(IW,NBLFOU)
        ENDDO
        ISTART = 0
        IW     = 0
        IDISP  = 0

        DO JM=0,NSMAX
          IW            = IW+NUBLITP
          IEND          = (IW-1)/NBLFOU
          NTABITP(1,JM) = ISTART+1
          NTABITP(2,JM) = IEND+1
          NTABITP(3,JM) = IDISP
          NTABITP(4,JM) = NUBLITP
          ISTART        = IW/NBLFOU
          IDISP         = MOD(IW,NBLFOU)
        ENDDO

        DO J=1,NRECITB
          NVBFITB(J) = 0
        ENDDO
        DO J=1,NRECITD
          NVBFITD(J) = 0
        ENDDO
        DO J=1,NRECITP
          NVBFITP(J) = 0
        ENDDO

        DO JM=0,NSMAX
          DO J=NTABITB(1,JM),NTABITB(2,JM)
            NVBFITB(J) = NVBFITB(J)+1
          ENDDO
        ENDDO
        DO JM=0,NSMAX
          DO J=NTABITD(1,JM),NTABITD(2,JM)
            NVBFITD(J) = NVBFITD(J)+1
          ENDDO
        ENDDO
        DO JM=0,NSMAX
          DO J=NTABITP(1,JM),NTABITP(2,JM)
            NVBFITP(J) = NVBFITP(J)+1
          ENDDO
        ENDDO
      ENDIF

      NBLIOIFD = ((NUBLITD*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIOIFB = ((NUBLITB*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIOIFP = ((NUBLITP*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU


!*       3.2   FOURIER WORK FILE (DIRECT TRANSFORM)
      NUBLDTCA = 2*NFLEVL*NG3D1N+2*NPSP
      IF(NFLEVG.GT.1) THEN
        NUBLDTCB = 2*NFLEVL*NG3D1P+2*NPSP
      ELSE
        NUBLDTCB = NUBLDTCA
      ENDIF
      IF(NFLEVG.GT.1) THEN
        NUBLDTCC = 2*NFLEVL*NG3D1M+2*NPSP
      ELSE
        NUBLDTCC = NUBLDTCA
      ENDIF
      NUBLDTCP = 2*NFPGT1
      NUBLDTTC = 2*NGTC
      NRECDTCA = (NUBLDTCA*(NSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECDTCB = (NUBLDTCB*(NSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECDTCC = (NUBLDTCC*(NSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECDTCP = (NUBLDTCP*(NSMAX+1)+(NBLFOU-1))/NBLFOU

      IF(LIOFOU1) THEN
        ISTART = 0
        IW     = 0
        IDISP  = 0

        DO JM=0,NSMAX
          IW             = IW+NUBLDTCA
          IEND           = (IW-1)/NBLFOU
          NTABDTCA(1,JM) = ISTART+1
          NTABDTCA(2,JM) = IEND+1
          NTABDTCA(3,JM) = IDISP
          NTABDTCA(4,JM) = NUBLDTCA
          ISTART         = IW/NBLFOU
          IDISP          = MOD(IW,NBLFOU)
        ENDDO
        ISTART = 0
        IW     = 0
        IDISP  = 0

        DO JM=0,NSMAX
          IW             = IW+NUBLDTCB
          IEND           = (IW-1)/NBLFOU
          NTABDTCB(1,JM) = ISTART+1
          NTABDTCB(2,JM) = IEND+1
          NTABDTCB(3,JM) = IDISP
          NTABDTCB(4,JM) = NUBLDTCB
          ISTART         = IW/NBLFOU
          IDISP          = MOD(IW,NBLFOU)
        ENDDO
        ISTART = 0
        IW     = 0
        IDISP  = 0

        DO JM=0,NSMAX
          IW             = IW+NUBLDTCC
          IEND           = (IW-1)/NBLFOU
          NTABDTCC(1,JM) = ISTART+1
          NTABDTCC(2,JM) = IEND+1
          NTABDTCC(3,JM) = IDISP
          NTABDTCC(4,JM) = NUBLDTCC
          ISTART         = IW/NBLFOU
          IDISP          = MOD(IW,NBLFOU)
        ENDDO
        ISTART = 0
        IW     = 0
        IDISP  = 0

        DO JM=0,NSMAX
          IW             = IW+NUBLDTCP
          IEND           = (IW-1)/NBLFOU
          NTABDTCP(1,JM) = ISTART+1
          NTABDTCP(2,JM) = IEND+1
          NTABDTCP(3,JM) = IDISP
          NTABDTCP(4,JM) = NUBLDTCP
          ISTART         = IW/NBLFOU
          IDISP          = MOD(IW,NBLFOU)
        ENDDO

        DO J=1,NRECDTCA
          NVBFDTCA(J) = 0
        ENDDO
        DO J=1,NRECDTCB
          NVBFDTCB(J) = 0
        ENDDO
        DO J=1,NRECDTCC
          NVBFDTCC(J) = 0
        ENDDO
        DO J=1,NRECDTCP
          NVBFDTCP(J) = 0
        ENDDO

        DO JM=0,NSMAX
          DO J=NTABDTCA(1,JM),NTABDTCA(2,JM)
            NVBFDTCA(J) = NVBFDTCA(J)+1
          ENDDO
        ENDDO
        DO JM=0,NSMAX
          DO J=NTABDTCB(1,JM),NTABDTCB(2,JM)
            NVBFDTCB(J) = NVBFDTCB(J)+1
          ENDDO
        ENDDO
        DO JM=0,NSMAX
          DO J=NTABDTCC(1,JM),NTABDTCC(2,JM)
            NVBFDTCC(J) = NVBFDTCC(J)+1
          ENDDO
        ENDDO
        DO JM=0,NSMAX
          DO J=NTABDTCP(1,JM),NTABDTCP(2,JM)
            NVBFDTCP(J) = NVBFDTCP(J)+1
          ENDDO
        ENDDO
      ENDIF

      NBLIODFA = ((NUBLDTCA*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIODFB = ((NUBLDTCB*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIODFC = ((NUBLDTCC*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIODFP = ((NUBLDTCP*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU

      NIOBFF   =  1
      NBLIOF   = MAX(NBLIOIFD,NBLIOIFB,NBLIOIFP,NBLIODFA,NBLIODFB,
     &            NBLIODFC,NBLIODFP)
      NRECIT   = MAX(NRECITB,NRECITD,NRECITP)
      NRECDTC  = MAX(NRECDTCA,NRECDTCB,NRECDTCC,NRECDTCP)
      IMRECS   = MAX(NRECIT,NRECDTC)
      NDSTRFOU = IMRECS*NBLFOU

      IF(LIOFOU1) THEN
        WRITE(NULOUT,'('' FOURIER WORKFILE 1 IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOFOU1= '',A,/'' NUBLITB= '',I6,
     &   '' NUBLITD= '',I6,'' NUBLITP= '',I6,'' NIOBFIT= '',I6/,
     &   '' NRECITB= '',I6,'' NRECITD= '',I6,'' NRECITP= '',I6,
     &   '' NBLIOIFB= '',I6,'' NBLIOIFD= '',I6,'' NBLIOIFP= '',I6
     &   )') CIOFOU1,NUBLITB,NUBLITD,NUBLITP,NIOBFIT,NRECITB,NRECITD,
     &   NRECITP,NBLIOIFB,NBLIOIFD,NBLIOIFP
        WRITE(NULOUT,'('' NUBLITTC= '',I6)') NUBLITTC

        WRITE(NULOUT,'('' NUBLDTCA='',I6,
     &   '' NUBLDTCB='',I6,'' NUBLDTCC='',I6,'' NUBLDTCP='',I6,
     &   /,'' NIOBFDT= '',I6,'' NRECDTCA='',I6,'' NRECDTCB='',I6,
     &   '' NRECDTCC='',I6,'' NRECDTCP='',I6,'' NBLIODFA='',I6,
     &   '' NBLIODFB='',I6,'' NBLIODFC='',I6,'' NBLIODFP='',I6)')
     &   NUBLDTCA,NUBLDTCB,NUBLDTCC,NUBLDTCC,NIOBFDT,NRECDTCA,NRECDTCB,
     &   NRECDTCC,NRECDTCP,NBLIODFA,NBLIODFB,NBLIODFC,NBLIODFP
        WRITE(NULOUT,'('' NRECIT='',I6,'' NRECDTC='',I6)')
     &   NRECIT, NRECDTC
        WRITE(NULOUT,'('' NIOBFF='',I6,'' NBLIOF='',I6,
     &   '' NDSTRFOU='',I8)')NIOBFF,NBLIOF,NDSTRFOU
      ENDIF

!*       3.3   FOURIER WORK FILE 15 (TRAJECTORY)
      NUBLITB5=2*2*NFLEVL+NFLEVL*2*(NFTHER+NFPASS)+2*NPSP
      NUBLITD5=2*NFLILT5
      NRECITB5=(NUBLITB5*(NSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECITD5=(NUBLITD5*(NSMAX+1)+(NBLFOU-1))/NBLFOU

      IF(LIOFOU15.AND.NG3D5.NE.0) THEN
        ISTART=0
        IW=0
        IDISP=0

        DO JM=0,NSMAX
          IW=IW+NUBLITB5
          IEND=(IW-1)/NBLFOU
          NTABITB5(1,JM)=ISTART+1
          NTABITB5(2,JM)=IEND+1
          NTABITB5(3,JM)=IDISP
          NTABITB5(4,JM)=NUBLITB5
          ISTART=IW/NBLFOU
          IDISP=MOD(IW,NBLFOU)
        ENDDO
        ISTART=0
        IW=0
        IDISP=0

        DO JM=0,NSMAX
          IW=IW+NUBLITD5
          IEND=(IW-1)/NBLFOU
          NTABITD5(1,JM)=ISTART+1
          NTABITD5(2,JM)=IEND+1
          NTABITD5(3,JM)=IDISP
          NTABITD5(4,JM)=NUBLITD5
          ISTART=IW/NBLFOU
          IDISP=MOD(IW,NBLFOU)
        ENDDO

        DO J=1,NRECITB5
          NVBFITB5(J)=0
        ENDDO
        DO J=1,NRECITD5
          NVBFITD5(J)=0
        ENDDO

        DO JM=0,NSMAX
          DO J=NTABITB5(1,JM),NTABITB5(2,JM)
            NVBFITB5(J)=NVBFITB5(J)+1
          ENDDO
        ENDDO
        DO JM=0,NSMAX
          DO J=NTABITD5(1,JM),NTABITD5(2,JM)
            NVBFITD5(J)=NVBFITD5(J)+1
          ENDDO
        ENDDO
      ENDIF

      NBLIOIFD5=((NUBLITD5*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIOIFB5=((NUBLITB5*(NSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIOIF5=MAX(NBLIOIFD5,NBLIOIFB5)
      NIOBFIF5=1
      IMRECS=MAX(NRECITB5,NRECITD5)
      NDSTRFOU5=IMRECS*NBLFOU
      IF(LIOFOU15.AND.NG3D5.NE.0) THEN
        WRITE(NULOUT,'('' FOURIER WORKFILE 15 IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOFOU15= '',A,/'' NUBLITB5= '',I6,
     &   '' NUBLITD5= '',I6,'' NIOBFIT5= '',I6,'' NRECITB5= '',I6/,
     &   '' NRECITD5= '',I6,'' NDSTRFOU5='',I8,
     &   '' NBLIOIFB5= '',I6,'' NBLIOIFD5= '',I6,'' NIOBFIF5= '',I6)')
     &   CIOFOU15,NUBLITB5,NUBLITD5,NIOBFIT5,NRECITB5,NRECITD5,
     &   NDSTRFOU5,NBLIOIFB5,NBLIOIFD5,NIOBFIF5
      ENDIF

!     ------------------------------------------------------------------

!*       4.    T-DT GRIDPOINT ARRAY.
!              ---------------------
      ILEN=NDLSUR*(NFLEVG*NG3D9+NG2D9)
      NBLIOT9=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFT9=NTASKS
      IF(LIOTMDT) THEN
        WRITE(NULOUT,'('' T-DT WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOTMDT '',A,/
     &   '' NBLIOT9='',I6,'' NIOBFT9= '',I6)')
     &   CIOTMDT,NBLIOT9,NIOBFT9
      ENDIF
!     ------------------------------------------------------------------

!*       5.    ACCUMALATION OF DIABATIC TENDENCIES (NMI)
!              -----------------------------------------
      NBLIOAT=JPLWFIO
      NIOBFAT=NTASKS
      IF(LIODTND) THEN
        WRITE(NULOUT,'('' A.D.T. WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIODTND '',A,/
     &   '' NBLIOAT='',I6,'' NIOBFAT= '',I6)')
     &   CIODTND,NBLIOAT,NIOBFAT
      ENDIF

!     ------------------------------------------------------------------

!*       6.    UNFITED POST-PROCESSED FIELDS
!              -----------------------------
      ILEN=NPROMA*NFPAUXB
      NBLIOGX=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFGX=NTASKS
      IF(LIOGAUX.AND.NFPAUXB.GT.0) THEN
        WRITE(NULOUT,'('' UNFITED PP FIELDS WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOGAUX '',A,/
     &   '' NBLIOGX='',I6,'' NIOBFGX= '',I6)')
     &   CIOGAUX,NBLIOGX,NIOBFGX
      ENDIF
!     ------------------------------------------------------------------

!*       7.    SURFACE FIELDS.
!              ---------------
      ILEN=NPROMA*NGP
      NBLIOGP=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFGP=NTASKS
      IF(LIOGPP ) THEN
        WRITE(NULOUT,
     &   '('' SURFACE FIELDS WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOGPP  '',A,/
     &   '' NBLIOGP='',I6,'' NIOBFGP= '',I6)')
     &   CIOGPP ,NBLIOGP,NIOBFGP
      ENDIF
      ILEN=NPROMA*NGP5
      NBLIOGP5=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFGP5=NTASKS
      IF(LIOGP5 ) THEN
        WRITE(NULOUT,
     &   '('' SURFACE FIELDS WORKFILE TRAJ IO PARAMETERS- TRAJ'')')
        WRITE(NULOUT,'('' CIOGP5  '',A,/
     &   '' NBLIOGP5='',I6,'' NIOBFGP5= '',I6)')
     &   CIOGP5 ,NBLIOGP5,NIOBFGP5
      ENDIF
      IF(LIOCFU.AND.LCUMFU ) THEN
        ILEN=NPROMA*NFDCFU
        NBLIOCF=((ILEN-1)/JPLWFIO+1)*JPLWFIO
        NIOBFCF=NTASKS
        WRITE(NULOUT,
     &   '('' CUM. FLUXES WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOCFU  '',A,/
     &   '' NBLIOCF='',I6,'' NIOBFCF= '',I6)')
     &   CIOCFU ,NBLIOCF,NIOBFCF
      ENDIF
      IF(LIOXFU.AND.LXFU) THEN
        ILEN=NPROMA*NFDXFU
        NBLIOXF=((ILEN-1)/JPLWFIO+1)*JPLWFIO
        NIOBFXF=NTASKS
        WRITE(NULOUT,
     &   '('' INST. FLUXES WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOXFU  '',A,/
     &   '' NBLIOXF='',I6,'' NIOBFXF= '',I6)')
     &   CIOXFU ,NBLIOXF,NIOBFXF
      ENDIF

!     ------------------------------------------------------------------

!*       8.    NMI
!              ---
      IORDR=3*(NXMAX+1)
      ILEN=IORDR*IORDR
      NBLIOSH=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NBLIOHO=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      ILEN=(NCMAX+1)*(NCMAX+2)
      NBLIOPI=((ILEN-1)/JPLWFIO+1)*JPLWFIO
      NIOBFSH=NTASKS
      NIOBFHO=NTASKS
      NIOBFPI=1
      IF(LIOHOU ) THEN
        WRITE(NULOUT,
     &   '('' NMI WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CIOSPH  '',A,/
     &   '' NBLIOSH='',I6,'' NIOBFSH= '',I6)')
     &   CIOSPH ,NBLIOSH,NIOBFSH
        WRITE(NULOUT,'('' CIOHOU  '',A,/
     &   '' NBLIOHO='',I6,'' NIOBFHO= '',I6)')
     &   CIOHOU ,NBLIOHO,NIOBFHO
      ENDIF
      IF( LIOPIN.AND.LRPIMP) THEN
        WRITE(NULOUT,'('' CIOPIN  '',A,/
     &   '' NBLIOPI='',I6,'' NIOBFPI= '',I6)')
     &   CIOPIN ,NBLIOPI,NIOBFPI
      ENDIF

      IF((NCONF.EQ.1.AND.LOBSC1).OR.NCONF/100.NE.9
     &                          .OR.NCONF/100.NE.7) THEN
        WRITE(NULOUT,'('' CLIOTR  '',A)') CLIOTR
      ENDIF

      IF(NCONF/100.EQ.1.AND.LVARLAN) THEN
        WRITE(NULOUT,'('' CLIOLAN  '',A)') CLIOLAN
      ENDIF

!     ------------------------------------------------------------------

!*       10.   UPPER AIR GRID-POINT WORKFILE
!              -----------------------------
      IF(LIOGPUA) THEN
        WRITE(NULOUT,'('' UPPER AIR GRIDPOINT WORKFILE IO PAR.'')')
        WRITE(NULOUT,'('' CIOGPUA '',A)') CIOGPUA
      ENDIF

!     ------------------------------------------------------------------

!*       16.    COMPUTE TOTAL BUFFER LENGTH NEEDED.
!              -----------------------------------
      IBLLTF=0
      IF(LIOFOU1) THEN
        IBLLTF=NIOBFIT*NBLFOU*NDGL
      ENDIF
      IF(LIOFOU15.AND.NG3D5.NE.0) THEN
        IBLLTF=MAX(IBLLTF,NIOBFIT5*NBLFOU*NDGL)
      ENDIF
      IF(LIOFOU1) THEN
        IBLLTF=MAX(IBLLTF,NIOBFDT*NBLFOU*NDGL)
      ENDIF
      IF(LIOLPOL) THEN
        IBLLTF=IBLLTF+NIOBFLP*NBLIOLP
      ENDIF
      IF (LAVCGL) THEN
        IBLLTF=IBLLTF+4*NBLCGL*NNBCGL
      ENDIF
      NBLMIO=MAX(IBLLTF,1)

      WRITE(NULOUT,'('' NBLMIO= '',I9)') NBLMIO

!     ------------------------------------------------------------------

!       17.    OPEN FILES.
!              -----------
      IF(LMLTSK) THEN
        IUSERS=NTASKS+1
      ELSE
        IUSERS=1
      ENDIF

      IF(LIOLPOL) THEN
        IMAXRECS=NSMAX+1
        CALL MIOOPEN(CIOLPOL,NIOLPOL,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOFOU1) THEN
        CALL MIOOPEN(CIOFOU1,NIOFOU1,'RAW',NDGL,IUSERS,LTRACEIO,
     &               .TRUE.)
      ENDIF

      IF(LIOFOU15.AND.NG3D5.NE.0) THEN
        CALL MIOOPEN(CIOFOU15,NIOFOU15,'RAW',NDGL,IUSERS,LTRACEIO,
     &               .TRUE.)
      ENDIF

      IF(LIOTMDT) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOTMDT,NIOTMDT,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOGPUA) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOGPUA,NIOGPUA,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOGAUX.AND.NFPAUXB.GT.0) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOGAUX,NIOGAUX,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIODTND) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIODTND,NIODTND,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOGPP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOGPP,NIOGPP,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOGP5) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOGP5,NIOGP5,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOTRPS) THEN
        IMAXRECS=(NDGEN-NDGSA+1)*(NSTOP+1)
        CALL MIOOPEN(CIOGPS5,NIOGPS5,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOTRPH.OR.LIOTRPS) THEN
        IMAXRECS=(NDGEN-NDGSA+1)*(NSTOP+1)
        CALL MIOOPEN(CIOGP95,NIOGP95,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF
      IF(LIOCFU.AND.LCUMFU) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOCFU,NIOCFU,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOXFU.AND.LXFU) THEN
        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOXFU,NIOXFU,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOHOU.AND..NOT.LNOINI) THEN
        IMAXRECS=NVMODM*(NXMAX+1)
        CALL MIOOPEN(CIOSPH,NIOSPH,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
        CALL MIOOPEN(CIOHOU,NIOHOU,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOPIN.AND..NOT.LNOINI.AND.LRPIMP) THEN
        IMAXRECS=5+2*NVMODM
        CALL MIOOPEN(CIOPIN,NIOPIN,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(.NOT.LMESSP .AND. ((NCONF.EQ.1.AND.LOBSC1).OR.NCONF/100.NE.9
     &       .OR.NCONF/100.NE.7)) THEN
        IMAXRECS=NSTOP-NSTART+NITNMI+2
        CALL MIOOPEN(CLIOTR,NIOTRFN,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(.NOT.LMESSP.AND.NCONF/100.EQ.1.AND.LVARLAN) THEN
        IMAXRECS=NMAXLAN
        CALL MIOOPEN(CLIOLAN,NIOLAFN,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOSPEC) THEN
        IMAXRECS=2
        IUSERS  =1
        CALL MIOOPEN(CIOSPEC,NIOSPEC,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF(LIOSPBUF) THEN      
        IMAXRECS=6
        IUSERS  =1
        CALL MIOOPEN(CIOSPBUF,NIOSPBUF,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
      ENDIF

      IF (LAVCGL.AND.LIOWKCGL) THEN
        IUSERS = 1
        CALL MIOOPEN (CWKCGL,NWKCGL,'RAW',NITER+1,IUSERS,LTRACEIO,
     &   .TRUE.)
      ENDIF

      IF (LAVCGL.AND.LIOEVCGL) THEN
        IUSERS = 1
        CALL MIOOPEN (CEVCGL,NEVCGL,'RAW',NITER+3,IUSERS,LTRACEIO,
     &   .TRUE.)
      ENDIF

      IF (LMPCGL.AND.LIOPCCGL) THEN
        IUSERS = 1
        CALL MIOOPEN (CCPCCGL,NPCCGL,'RAW',NITER+3,IUSERS,LTRACEIO,
     &   .TRUE.)
      ENDIF


      IF (LFPOS) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IUSERS = 1
        IF (NGP.GT.0.AND.LIOSSU) THEN
          CALL MIOOPEN(CIOSSU,NIOSSU,'RAW',IMAXRECS,IUSERS,LTRACEIO,
     &     .TRUE.)
        ENDIF
        IF (NFDCFU.GT.0.AND.LIOSCF) THEN
          CALL MIOOPEN(CIOSCF,NIOSCF,'RAW',IMAXRECS,IUSERS,LTRACEIO,
     &     .TRUE.)
        ENDIF
        IF (NFDXFU.GT.0.AND.LIOSXF) THEN
          CALL MIOOPEN(CIOSXF,NIOSXF,'RAW',IMAXRECS,IUSERS,LTRACEIO,
     &     .TRUE.)
        ENDIF
        IF (NFGPUA.GT.0.AND.LIOSUA) THEN
          CALL MIOOPEN(CIOSUA,NIOSUA,'RAW',IMAXRECS,IUSERS,LTRACEIO,
     &     .TRUE.)
        ENDIF
      ENDIF 

! -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUIOS
