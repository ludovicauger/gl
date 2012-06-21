SUBROUTINE ELSWA3

!**** ELSWA3
!     -------

!     Purpose. Tranferrring the spectral state variable to an array
!     -------- holding the grid-point E+I area of all type 0 variables
!              splitted in packets suitable for scan2m scanning
!              and holding <eta star> as spectral coefficients in case
!              radiative upper boundary condition on departure from
!              coupling files is active.

!**   Interface.
!     ----------

!        Explicit arguments :
!        --------------------
!               None.

!        Implicit arguments :  Dimensions, I/O parameters, scanning parameters
!        --------------------  many control varaibles

!     Method.
!     -------  This subroutine is based on
!             - a part of STEPO (corresponding to a monotask run of elinv)
!             - a part of SCAN2MSM, corresponding to a monotask run
!               of allocation, Fourier data reading and inverse transformation
!               to state variable GT0, with configuration 'A' and all
!               derivatives required for a normal timestep of direct model

!              Each time a packet of GT0 is ready, it is packed into PCAF3

!     Externals.
!     ----------
!               ELINVM and below  - inverse y-Fourier transform
!               SC2CGAP           - compute pointers for gridpoint array
!               SC2RDF and below  - read in fourier data
!               FTINV  and below  - inverse Fourier tranform
!               EPAK3W            - selection and transfer of E+I area of domain

!       NOTE : THIS VERSION IGNORES THE I/O SCHEMES ON FOURIER DATA
!              This option can be restored by copying the relevant lines
!              from STEPO and SCAN2MSM when they are activated in Aladin

!     Reference.
!     ----------
!        Arpege/Aladin documentation and also documentation of Arepeg/IFS

!     Author.
!     -------
!        Alain Joly, CNRM/GMAP

!     Modifications.
!     --------------
!        2/10/92, original no-I/O version
!        Modified 95-06-04 :  F90-LD
!        Modified 96-05-22 : V.I. & L.D. clean coupling
!        Modilied 96-06-04 : L.D. -> AL06
!        Modified 97-04-04 : Maria S. (AL06/canari)
!        Modified 98-06-15 : P. Le Moigne (AL09, add pointers for ozone)
!        Modified 99-03-31 : R. El Khatib NRUBC=2, cleanups.
!        Modified 99-11-09 : P. Le Moigne ZGT0F layout.
!        Modified 99-11-21 : G. Radnoti no use of NSLBCT if LMESSP
!        Modified 00-04-05 : C. Soci add call of ERDLSGRAD
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGLG    ,NDGL, NDGSAL   ,NDLON    ,NDLSUR   ,&
            &NFLEVG   ,NPROMAG  ,NGT0     ,NGT1     ,LADER    ,&
            &NPROMA   ,NGPBLKS  ,NSPEC2   ,NG2D0    ,NG2D1    ,&
            &NG3D0    ,NG3D1    ,NMSMAX   ,NSMAX    ,NUMP
USE YEMDIM   , ONLY : NG3D3    ,NG2D3
USE YOMCT0   , ONLY : NCONF    ,NFFTCR   ,LIOFOU1  ,LMESSP   ,NPRTRV   ,LRUBC
USE YOMIOS   , ONLY : NIOFOU1  ,NUBLITB  ,NUBLITD  ,NBLIOIFB ,&
            &NBLIOIFD ,NBLIODFA
USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
USE YOMFFT   , ONLY : NFFTW
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YEMGT3B  , ONLY : NLENGT3B ,NEDLST
USE YOMGEM   , ONLY : NBDYSZ   ,NGPTOT   ,NGPTOTMX ,NSTAGP
USE YOMDYN   , ONLY : NRUBC
USE YOMGC    , ONLY : OROG
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M   ,NESM0
USE YEMDYN   , ONLY : HDRUBC
USE YOMMP    , ONLY : NULTPP   ,MYSETW
USE YEMCT0   , ONLY : LRDLSG

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IAT0, IBL, IBUFLEN, IDIVT0, IDUM, IEND, IENDROW,&
             &IEVT0, IFLDSFLT, IFLDSGT0, IFLDSGTMX, IFLEN0, &
             &IGEND, IGST, IGT0, IHVT0, IHVT0L, IHVT0M, &
             &IIT0, IIT0L, IIT0M, ILENB, ILT0, ILT0L, ILT0M, &
             &IM, IMLAT, IN, INM, INUL, IO3T0, IO3T0L, &
             &IO3T0M, IOFF, IPSP, IQT0, IQT0L, IQT0M, IROF, &
             &ISPD0, ISPD0L, ISPD0M, ISPFIELDS, ISPT0, &
             &ISPT0L, ISPT0M, IST, ISTRIDE, ISTROW, ISVD0, &
             &ISVD0L, ISVD0M, ISVT0, ISVT0L, ISVT0M, ITT0, &
             &ITT0L, ITT0M, IUT0, IUT0L, IVORT0, IVT0, &
             &IVT0L, IWORK, J4N, JGL, JKGLO, JMLOC, JSLBR, &
             &JI, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDER, LLEVT, LLGP, LLOROG

!     LOCAL REAL SCALARS
REAL_B :: ZARG


INTERFACE
#include "sc2rdf.h"
END INTERFACE

!     ZGT0F  : gp data out of fourrier transforms
!     ZGT0   : gridpoint data row
!     ZGT3   : gridpoint data row shaped for E+I extraction
!     ZGEOTOP: gridpoint geopotential on top of the atmosphere

REAL_B, ALLOCATABLE :: ZGT0F(:,:), ZGT0(:,:,:), ZGT3(:,:),ZGT0FR(:,:)
REAL_B, ALLOCATABLE :: ZGEOTOP(:), ZSPEC(:)

REAL_B, ALLOCATABLE :: PWORK (:)
CHARACTER*1 CLCONF

INTEGER_M, ALLOCATABLE :: ITABLE0(:,:,:)
INTEGER_M :: IVAR0(NPRTRV)

!---------------------------------------------------------------------

!     0.     GREETINGS PRINTS OUT
!            --------------------

WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) ' == ELSWA3 == ARPEGE ALADIN COUPLING SET-UP'
WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) ' EXPECTED LENGTH = ',NEDLST*(NG3D3*NFLEVG+NG2D3)
WRITE (NULOUT,*) ' NLENGT3B/2 = ',NLENGT3B/2
WRITE (NULOUT,*) ' '

!     1.     GENERAL SETUP
!            -------------

IF ( NCONF /= 701 ) THEN
  CLCONF = 'A'
  LLDER=.TRUE.
  IGT0=NGT0
  IFLEN0=NG3D0+NG2D0
  IFLDSGTMX = NG3D0*((NFLEVG-1)/NPRTRV+1)+NG2D0
ELSE
  CLCONF = '1'
  LLDER=.FALSE.
  IGT0=NGT1
  IFLEN0=NG3D1+NG2D1
  IFLDSGTMX = NG3D1*((NFLEVG-1)/NPRTRV+1)+NG2D1
ENDIF
LLOROG=.FALSE.
LLEVT=.FALSE.
IPSP=1
IWORK=NDLSUR*NFFTW*NFFTCR
IBUFLEN=NGPTOTMX*IFLDSGTMX
ALLOCATE(ITABLE0(2,IFLEN0,NPRTRV))
ISPFIELDS=1


!     2.     FIRST FOURIER TRANSFORMS
!            ------------------------

CALL ELINVH(CLCONF)

!     3.     SECOND FOURIER TRANSFORMS & GRIDOINT COMPUTATION
!            ------------------------------------------------

ALLOCATE(PWORK(IWORK))
ALLOCATE(ZGT0F(IGT0,NPROMAG))
ALLOCATE(ZGT3(NDLON,IGT0))
IF (NRUBC == 2) THEN
  ALLOCATE(ZGT0(NPROMA,IGT0,NGPBLKS))
  ALLOCATE(ZGEOTOP(NBDYSZ))
  ALLOCATE(ZGT0FR(NPROMAG,IGT0))
ENDIF

SM_PACKETS_LOOP : DO JSLBR=NDGSAL,NSLBR

  IMLAT=JSLBR
  IF (LMESSP.OR.NSLBCT(3,IMLAT)  ==  1) THEN

! i   3.1 PREPARATION
    IF (LMESSP) THEN
      ISTROW=1
      IENDROW=MIN(NDGL,NULTPP(MYSETW))
    ELSE
      ISTROW=MAX(1,NSLBCT(1,IMLAT))
      IENDROW=MIN(NDGLG,NSLBCT(2,IMLAT))
    ENDIF
    ZGT0F(:,:)=_ZERO_

!*    3.2   COMPUTE ADRESSES & DIMENSION

    CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
     &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
     &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
     &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
     &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IEVT0,IAT0,INUL &
     &,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDER,LLOROG,LLEVT,IPSP &
     &,NFLEVG)

!dd   for LMESSP is not taken into account ISTRIDE, it is supposed
!dd   to be 2*IFLDSFLT, so IFLDSFLT must be increased in the case
!dd   of NRUBC>0, because GT0BUF has longer stride
    IF (NRUBC > 0.AND.LMESSP) THEN
      IFLDSFLT=IFLDSFLT+1
    ENDIF

!     3.3    READ IN FOURIER DATA (AND UPPER AIR GRIDPOINT).

    IF (CLCONF == 'A') THEN
      ILENB=NBLIOIFD
    ELSEIF(CLCONF == '1') THEN
      ILENB=NBLIODFA
    ELSE
      CALL ABOR1('ELSWA3 : INTERNAL ERROR CLCONF')
    ENDIF
    IF (LADER.AND.LLDER) THEN
      ISTRIDE=NUBLITD
    ELSE
      ISTRIDE=NUBLITB
    ENDIF
    CALL SC2RDF(LIOFOU1,ISTROW,IENDROW,IFLDSFLT,NSTAGT0B &
     &,ILENB,NIOFOU1,GT0BUF,NLENGT0B,ZGT0F,ISTRIDE,IGT0)

!     3.4   COMPUTE DERIVATIVES IN FOURIER SPACE

    IF (LLDER) THEN
      CALL ESC2XD(ISTROW,IENDROW,LLDER &
       &,ZGT0F(IUT0,1),ZGT0F(IVT0,1),ZGT0F(IHVT0,1)&
       &,ZGT0F(ISVT0,1),ZGT0F(ISPT0,1),ZGT0F(IUT0L,1)&
       &,ZGT0F(IVT0L,1),ZGT0F(IHVT0L,1),ZGT0F(ISVT0L,1)&
       &,ZGT0F(ISPT0L,1),IGT0)
    ENDIF

!     3.5   INVERSE FOURIER TRANSFORM

    CALL FTINV(ISTROW,IENDROW,ZGT0F,PWORK,IWORK,IFLDSGT0,IGT0)

!     3.6   GRIDPOINT COMPUTATION

!     3.6.1 Radiative upper boundary condition

!         Compute gridpoint geopotential on top of the atmosphere if
!         Radiative upper boundary condition on departure from coupling files
    IF (NRUBC == 2) THEN
      IF (LMESSP) THEN
!             Transpose the longitudinal fft data structure to grid columns
        CALL SUTRINV(CLCONF,IVAR0,ITABLE0,IFLEN0,LLDER,LLOROG)
        CALL TRLTOG(ZGT0F,ZGT0,IFLDSGT0,IGT0,IBUFLEN,IVAR0,ITABLE0,IFLEN0,IGT0)
!             Loop on NPROMA-sized rows :
        IROF=0
        DO JKGLO=1,NGPTOT,NPROMA
          IGST=1
          IGEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IOFF=JKGLO
          CALL GPGEOTOP(IGST,IGEND,OROG(IOFF),ZGT0(1,ITT0,IBL),&
           &ZGT0(1,IQT0,IBL),ZGT0(1,ILT0,IBL),ZGT0(1,IIT0,IBL),&
           &ZGT0(1,ISPT0,IBL),ZGEOTOP(IOFF))
        ENDDO
      ELSE
!             Compute the current packet :
        IGST=NCIST(ISTROW)
        IGEND=NCIEND(IENDROW)
        IOFF=NSTAGP(NSLBCT(1,IMLAT))
        DO JJ=1,IGT0
          DO JI=IST,IEND
            ZGT0FR(JI,JJ)=ZGT0F(JJ,JI)
          ENDDO
        ENDDO
        CALL GPGEOTOP(IGST,IGEND,OROG(IOFF),ZGT0FR(1,ITT0),&
         &ZGT0FR(1,IQT0),ZGT0FR(1,ILT0),ZGT0FR(1,IIT0),&
         &ZGT0FR(1,ISPT0),ZGEOTOP(IOFF))
      ENDIF
    ENDIF

!     3.6.2 Transfer of I+E area to GT3BUF for this packet

    LLGP=.TRUE.
    DO JGL=ISTROW,IENDROW
      IST = NCIST(JGL)
      IEND = NCIEND(JGL)
      DO JJ=1,IGT0
        DO JI=IST,IEND
          ZGT3(JI-IST+1,JJ)=ZGT0F(JJ,JI)
        ENDDO
      ENDDO
      CALL EPAK3W(ZGT3,NDLON,IFLDSGT0,JGL,LLGP)
    ENDDO

  ENDIF

ENDDO SM_PACKETS_LOOP

DEALLOCATE(PWORK)
DEALLOCATE(ZGT3)
DEALLOCATE(ZGT0F)
IF (NRUBC == 2) THEN
  DEALLOCATE(ZGT0)
  DEALLOCATE(ZGT0FR)
ENDIF
IF (LMESSP.AND.ALLOCATED(GT0BUF)) THEN
  DEALLOCATE(GT0BUF)
ENDIF
IF (LRDLSG .AND. NCONF==1) THEN
  CALL ERDLSGRAD
ENDIF

!     4.     COMPUTATION OF SPECTRAL GEOPOTENTIAL ON TOP OF ATMOSPHERE
!            ---------------------------------------------------------

IF (NRUBC == 2) THEN
  ALLOCATE(ZSPEC(NSPEC2))
    CALL EREESPE(1,1,ZSPEC,ZGEOTOP)
  DEALLOCATE(ZGEOTOP)
!       Diffuse
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO J4N=0,NCPL4M(IM)-1
      IN=J4N/4
      INM=NESM0(IM)+J4N
      ZARG=REAL(IM,JPRB)**2/REAL(NMSMAX,JPRB)**2+REAL(IN,JPRB)**2/REAL(NSMAX, &
       &JPRB)**2
      ZSPEC(INM)=ZSPEC(INM)/(_ONE_+HDRUBC*(ZARG)**2)
    ENDDO
  ENDDO
!       Fill boundary spectral fields array
  LLGP=.FALSE.
  CALL EPAK3W(ZSPEC,NSPEC2,ISPFIELDS,IDUM,LLGP)
  DEALLOCATE(ZSPEC)
ENDIF

DEALLOCATE(ITABLE0)

RETURN
END SUBROUTINE ELSWA3
