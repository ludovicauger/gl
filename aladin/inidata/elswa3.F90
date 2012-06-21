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
!               SC2CGAP           - compute pointers for gridpoint array
!               ETRANSINVH        - inverse Fourier tranform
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
!        Modified 00-11-14 : C. Fischer remove LIO features
!                 01-03-19 : G. Radnoti: significant rewriting
!                            to be package-conform: filling GT3BUF done below
!                            the package (true passed to etransinvh means that),
!                            after that only RUBC business + ERDLSGRAD
!        R. El Khatib : 01-12-06 Cleaning sm variables                           
!        Modified 02-03-22 : A. Bogatchev: remove reference for NFFTCR,NUBLITB,
!                            NUBLITD,NSLBR
!        Modified 02-09-30 : P. Smolikova - interface to SC2CGAP for d4 in NH
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGENL, NDGLG    ,NDGLG, NDGSAL   ,NDLON    ,NDLSUR   ,&
            &NFLEVG   ,NGT0     ,NGT1     ,LADER    ,&
            &NPROMA   ,NGPBLKS  ,NSPEC2   ,NG2D0    ,NG2D1    ,&
            &NG3D0    ,NG3D1    ,NMSMAX   ,NSMAX    ,NUMP
USE YEMDIM   , ONLY : NG3D3    ,NG2D3
USE YOMCT0   , ONLY : NCONF    ,NPRTRV   ,LRUBC, NPRGPEW
USE YOMSC2   , ONLY : NCIST    ,NCIEND 
USE YEMGT3B  , ONLY : NLENGT3B ,NEDLST
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOT   ,NGPTOTMX ,NSTAGP
USE YOMDYN   , ONLY : NRUBC
USE YOMGC    , ONLY : OROG
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M   ,NESM0
USE YEMDYN   , ONLY : HDRUBC
USE YOMMP    , ONLY : MYSETW, LSPLIT
USE YEMCT0   , ONLY : LRDLSG
USE YOMOMPDIST, ONLY : GPP

!     ------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IAT0, IBL, IDIVT0, IDUM, IEND, IENDROW,&
             &IEVT0, IFLDSFLT, IFLDSGT0, IFLEN0, &
             &IGEND, IGST, IGT0, IHVT0, IHVT0L, IHVT0M, &
             &IIT0, IIT0L, IIT0M, ILT0, ILT0L, ILT0M, &
             &IM, IN, INM, INUL, IO3T0, IO3T0L, &
             &IO3T0M, IOFF, IPSP, IQT0, IQT0L, IQT0M, &
             &ISPD0, ISPD0L, ISPD0M, ISPFIELDS, ISPT0, &
             &ISPT0L, ISPT0M, IST, ISVD0, &
             &ISVD0L, ISVD0M, ISVT0, ISVT0L, ISVT0M, ITT0, &
             &ITT0L, ITT0M, IUT0, IUT0L, IVORT0, IVT0, &
             &IVT0L, J4N, JGL, JKGLO, JMLOC, &
             &JI, JJ, JFLD

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLDER, LLEVT, LLGP, LLOROG

! * LOCAL REAL SCALARS:
REAL_B :: ZARG

! * LOCAL REAL ARRAYS:
!   - ZGEOTOP: gridpoint geopotential on top of the atmosphere
REAL_B, ALLOCATABLE :: ZGEOTOP(:)
REAL_B, ALLOCATABLE :: ZSPEC(:),ZGT3(:,:),ZGP(:,:)

! * LOCAL CHARACTER SCALARS:
CHARACTER*9 CLCONF

! * LOCAL INTEGER ARRAYS:
INTEGER_M, ALLOCATABLE :: ITABLE0(:,:,:)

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
CLCONF='0AA000000'
IF ( NCONF /= 701 ) THEN 
  LLDER=.TRUE.
ELSE
  LLDER=.FALSE.
ENDIF
CALL ETRANSINVH(CLCONF)
IPSP=1
LLEVT=.FALSE.
LLOROG=.FALSE.
CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L &
     &,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0 &
     &,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L &
     &,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M &
     &,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IEVT0,IAT0,INUL &
     &,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDER,LLOROG,LLEVT,IPSP &
     &,NFLEVG,INUL,INUL,INUL,INUL)
IF (NRUBC > 0) THEN
        IFLDSFLT=IFLDSFLT+1


!       GRIDPOINT COMPUTATION

!      Radiative upper boundary condition

!         Compute gridpoint geopotential on top of the atmosphere if 
!         Radiative upper boundary condition on departure from coupling files
        IFLEN0=NG3D1+NG2D1
        ALLOCATE(ITABLE0(2,IFLEN0,NPRTRV))
        ISPFIELDS=1 
!             Transpose the longitudinal fft data structure to grid columns
!             Loop on NPROMA-sized rows :
        DO JKGLO=1,NGPTOT,NPROMA
          IGST=1
          IGEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/NPROMA+1
          IOFF=JKGLO
!RG: GPP is provided by inv_transforms  
          CALL GPGEOTOP(IGST,IGEND,OROG(IOFF),GPP(1,ITT0,IBL),&
           &GPP(1,IQT0,IBL),GPP(1,ILT0,IBL),GPP(1,IIT0,IBL),&
           &GPP(1,ISPT0,IBL),ZGEOTOP(IOFF))
        ENDDO
ENDIF
IF ( NCONF /= 701 ) THEN
  IGT0=NGT0
ELSE
  IGT0=NGT1
ENDIF
!RG: The loops below mimic trltog in case of no communications needed
IF (LSPLIT.OR.NPRTRV>1.OR.NPRGPEW>1) CALL ABOR1('ELSWA3: LSPLIT OR B-LEVEL PARAL. NOT READY')
ALLOCATE(ZGT3(NDLON,IGT0))
ALLOCATE(ZGP(NGPTOT,IGT0))
DO JFLD=1,IGT0 
DO JKGLO=1,NGPTOT,NPROMA 
    IBL=(JKGLO-1)/NPROMA+1
    IGEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JI=1,IGEND
     ZGP(NPROMA*(IBL-1)+JI,JFLD)=GPP(JI,JFLD,IBL)
    ENDDO 
ENDDO
ENDDO
IENDROW=NDGENL
DO JGL=1,IENDROW
      DO JJ=1,IGT0
        IST=(JGL-1)*NDLON+1
        IEND=JGL*NDLON
        DO JI=IST,IEND 
          ZGT3(JI-IST+1,JJ)=ZGP(JI,JJ)
        ENDDO
      ENDDO
      CALL EPAK3W(ZGT3,NDLON,IFLDSGT0,JGL,.TRUE.)
ENDDO
DEALLOCATE(ZGT3)
DEALLOCATE(ZGP)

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
  DEALLOCATE(ZGEOTOP)
  DEALLOCATE(ITABLE0)
ENDIF

!---------------------------------------------------------------------

RETURN
END SUBROUTINE ELSWA3
