SUBROUTINE SUIOS


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSUR   ,&
            &NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,&
            &NFGPUA   ,NGTC     ,NG2D9    ,NG3D9    ,NG3D5    ,&
            &NG3D1N   ,NFLILT0  ,NFLILT5  ,NSMAX    ,NSPOLEG  ,&
            &NCMAX    ,NXMAX    ,NLEI3    ,NLED1    ,NLED3    ,&
            &NFPGT1   ,NFPAUXB  ,NFPGT0B
USE YOMDPHY  , ONLY : NGP      ,NGP5
USE YOMCT0   , ONLY : CNMEXP   ,NCONF    ,NTASKS   ,NSTART   ,&
            &NSTOP    ,NPRTRW   ,LCRAYPVP ,LMLTSK   ,&
            &LFPOS    ,LOBSC1   ,LMESSP
USE YOMCT0B  , ONLY : LECMWF
USE YOMIOS   , ONLY : JPLWFIO  ,&
            &CIOSPRF  ,CIOTMRF  ,&
            &CIOSURF  ,CIOFURF  ,CIODDHRF ,CIOXURF  ,CFRCF    ,&
            &CIOGUARF ,&
            &NBLIOLP  ,&
            &NLEI3D   ,NSPOLEGD ,&
            &NUBLITB  ,NUBLITD  ,NUBLITP  ,&
            &NUBLITB5 ,NUBLITD5 ,&
            &NUBLDTCA ,NUBLDTCB ,NUBLDTCC ,&
            &NUBLDTCP ,&
            &NBLMIO   ,&
            &NPCKFT9  ,NEXPBT9  ,&
            &NPCKFGU  ,NEXPBGU  ,&
            &NPCKFGP  ,NEXPBGP  ,&
            &NPCKFGP5 ,NEXPBGP5 ,&
            &NPCKFCF  ,NEXPBCF  ,&
            &NPCKFXF  ,NEXPBXF  ,&
            &NPCKFGX  ,NEXPBGX  ,&
            &NUBLITTC ,NUBLDTTC
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
USE YOMXFU   , ONLY : NFDXFU   ,LXFU
USE YOMNMIA  , ONLY : NITNMI   ,NVMODM   ,LRPIMP   ,LNOINI
USE YOMCVA   , ONLY : NVADIM
USE YOMMP    , ONLY : NPSP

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

IMPLICIT NONE

#include "namios.h"

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLLTF, IDISP, IEND, ILEN, IMAXRECS, IMRECS,&
             &IORDR, ISTART, IUSERS, IW, J, JM


!     ------------------------------------------------------------------

!*       1.    PARAMETERS UNDER USER CONTROL.
!              ------------------------------

!*       1.1   SET DEFAULT VALUES

!        1.1.1 Set implicit default values

CFRCF    = 'rcf'
CIOTMRF  = 'tmrf'
CIOGUARF = 'guarf'
CIOSPRF  = 'srf'
CIOSURF  = 'surf'
CIOFURF  = 'furf'
CIOXURF  = 'xurf'
CIODDHRF = 'ddhrf'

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

!        1.1.2 Modify default values according to LECMWF


IF (LECMWF) THEN
  IF(LCRAYPVP) THEN
    IF(NCONF == 1.AND.LOBSC1.AND.NSMAX >= 106) THEN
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
WRITE(NULOUT,'('' NPCKFGP = '',I2,'' NEXPBGP= '',I2,&
              &'' NPCKFT9 = '',I2,'' NEXPBT9= '',I2,&
              &'' NPCKFGU = '',I2,'' NEXPBGU= '',I2,&
              &'' NPCKFGP5= '',I2,'' NEXPBGP5='',I2)')&
   &NPCKFGP,NEXPBGP,NPCKFT9,NEXPBT9,NPCKFGU,NEXPBGU,&
   &NPCKFGP5,NEXPBGP5
WRITE(NULOUT,'('' NPCKFCF = '',I2,'' NEXPBCF= '',I2,&
              &'' NPCKFXF = '',I2,'' NEXPBXF= '',I2,&
              &'' NPCKFGX = '',I2,'' NEXPBGX= '',I2)')&
   &NPCKFCF,NEXPBCF,NPCKFXF,NEXPBXF,NPCKFGX,NEXPBGX

!     ------------------------------------------------------------------

!*       2.    LEGENDRE POLONOMIALS.
!              ---------------------

IF (LMESSP) THEN
  NLEI3D   = (NLEI3-1)/NPRTRW+1
  NSPOLEGD = NSPOLEG
ELSE
  NLEI3D   = 1
  NSPOLEGD = 1
ENDIF

!     ------------------------------------------------------------------


!*       3.    FOURIER WORKFILES.
!              ------------------

!*       3.1   FOURIER WORK FILE (INVERSE TRANSFORM)
NUBLITB = 2*2*NFLEVL+NFLEVL*2*(NFTHER+NFPASS)+2*NPSP
NUBLITD = 2*NFLILT0
NUBLITP = 2*NFPGT0B
NUBLITTC= 2*NGTC




!*       3.2   FOURIER WORK FILE (DIRECT TRANSFORM)
NUBLDTCA = 2*NFLEVL*NG3D1N+2*NPSP
IF(NFLEVG > 1) THEN
  NUBLDTCB = 2*NFLEVL*NG3D1P+2*NPSP
ELSE
  NUBLDTCB = NUBLDTCA
ENDIF
IF(NFLEVG > 1) THEN
  NUBLDTCC = 2*NFLEVL*NG3D1M+2*NPSP
ELSE
  NUBLDTCC = NUBLDTCA
ENDIF
NUBLDTCP = 2*NFPGT1
NUBLDTTC = 2*NGTC

!*       3.3   FOURIER WORK FILE 15 (TRAJECTORY)
NUBLITB5=2*2*NFLEVL+NFLEVL*2*(NFTHER+NFPASS)+2*NPSP
NUBLITD5=2*NFLILT5

!     ------------------------------------------------------------------

!*       16.    COMPUTE TOTAL BUFFER LENGTH NEEDED.
!              -----------------------------------
IBLLTF=0
NBLMIO=MAX(IBLLTF,1)

WRITE(NULOUT,'('' NBLMIO= '',I9)') NBLMIO

!     ------------------------------------------------------------------


! -------------------------------------------------------------------

RETURN
END SUBROUTINE SUIOS
