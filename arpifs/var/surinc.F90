SUBROUTINE SURINC

!**** *SURINC*   - Routine to initialize incremental variational jobsn

!     Purpose.
!     --------
!           Initialize resolution of internal loop
!**   Interface.
!     ----------
!        *CALL* *SURINC

!        Explicit arguments : none
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMRINC

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-01-29
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by F. Rabier: 93-12-10 Possibility of writing trajectory
!                               at lower resolution
!        J.N. Thepaut: 94-08-04 Introduction of a switch to hard constrain the
!                               humidity field to remain reasonable in the
!                               minimisation at lower resolution
!        L. Isaksen:   95-06-06 Reordering of spectral arrays
!        M. Fisher:    96-08-01 Make I/O optional
!        A. Horanyi:   92-11-03 3DVAR ALADIN
!        M. Torki  :   99-04-16 Option to use Multi-incremental
!        A. Peuch  :   00-08-21 Introduction of LO3FILT,O3NLMINO3 and O3NLCURV
!     --------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NPROMA   ,NSMAX   ,NSEFRE, NFLEVG   ,&
                 &    NS3D,  NS2D  ,LSPO3
USE YOMDPHY  , ONLY : NGPP     ,NVPD
USE YOMLAP   , ONLY : NATLM0
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : LELAM    ,NCONF
USE YOMCT0B  , ONLY : LECMWF
USE YOMRINC  , ONLY : NTLMAX   ,NTLEFRE  ,NTLPEC2G  ,NTLVADIM, &
            &QNLMINQ  ,QNLCURV
USE YOMVAR   , ONLY : LTOVSCV
USE YOMCVA   , ONLY : NVA3D    ,NVA2D   ,NVATOV
USE YOMWAVELET, ONLY : LJBWAVELET, N_WAVELET_CUTOFFS,N_WAVELET_SCALES

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JSCALE, ISCALE, INPM1, INPP1, IFRE, IVAFIE, JFIE, INSM, JM

#include "namrinc.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values

NTLMAX=NSMAX
QNLMINQ=1.0E-7_JPRB
QNLCURV=2.0E+6_JPRB

!        1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
ELSE
ENDIF

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

CALL POSNAM(NULNAM,'NAMRINC')
READ(NULNAM,NAMRINC)
IF (.NOT. LELAM) THEN
  NTLEFRE=(NTLMAX+1)*(NTLMAX+1)
  NTLPEC2G=(NTLMAX+1)*(NTLMAX+2)
ELSE
  NTLEFRE=NSEFRE
  NTLPEC2G=NSEFRE
ENDIF

INSM=1
DO JM=0,NTLMAX
  NATLM0(JM)=INSM
  INSM=INSM+(NTLMAX+1-JM)*2
ENDDO

!     ------------------------------------------------------------------

!        2.2 Calculate length of input control vector

IF (NCONF/100 == 1) THEN
  IVAFIE=0
  DO JFIE=1,NS3D
    IVAFIE = IVAFIE + NVA3D(JFIE)*NFLEVG
  ENDDO
  DO JFIE=1,NS2D
    IVAFIE = IVAFIE + NVA2D(JFIE)
  ENDDO

  IF (LJBWAVELET) THEN
    NTLVADIM = 0
    DO JSCALE=1,N_WAVELET_SCALES+1
      ISCALE=JSCALE
      IF (N_WAVELET_CUTOFFS(JSCALE)<=NTLMAX) EXIT
    ENDDO
    DO JSCALE=ISCALE,N_WAVELET_SCALES+1
      IF (JSCALE == ISCALE) THEN
        INPM1=NTLMAX
      ELSE
        INPM1=N_WAVELET_CUTOFFS(JSCALE-1)
      ENDIF
      IF (JSCALE >= N_WAVELET_SCALES) THEN
        INPP1=-1
      ELSE
        INPP1=N_WAVELET_CUTOFFS(JSCALE+1)
      ENDIF

      IFRE = (INPM1+1)*(INPM1+1) - (INPP1+1)*(INPP1+1)

      NTLVADIM = NTLVADIM + IFRE*IVAFIE
    ENDDO
  ELSE
    NTLVADIM = IVAFIE*(NTLMAX+1)*(NTLMAX+1)
  ENDIF

  IF (LTOVSCV) NTLVADIM = NTLVADIM + NVATOV
ENDIF

!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(NULOUT,'('' NAMELIST NAMRINC '')')
WRITE(NULOUT,NAMRINC)

RETURN
END SUBROUTINE SURINC
