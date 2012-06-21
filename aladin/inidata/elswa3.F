      SUBROUTINE ELSWA3 (KBEG, KBLOCKS)

!**** ELSWA3
!     -------

!     Purpose. Tranferrring the spectral state variable to an array
!     -------- holding the grid-point E+I area of all type 0 variables
!              splitted in packets suitable for scan2m scanning

!**   Interface.
!     ----------

!        Explicit arguments :  KBEG   - actual position in GT3BUF
!        -------------------- 
!                                       NEDLST*(NG3D3*NFLEVG+NG2D3)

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
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON    ,NDLSUR   ,
     &            NFLEVG   ,NPROMAG  ,NGT0     ,NGT1     ,LADER
      USE YEMDIM   , ONLY : NG3D3    ,NG2D3
      USE YOMCT0   , ONLY : NCONF    ,NFFTCR   ,LIOFOU1  ,LMESSP   ,
     &            LRUBC
      USE YOMIOS   , ONLY : NIOFOU1  ,NUBLITB  ,NUBLITD  ,NBLIOIFB ,
     &            NBLIOIFD ,NBLIODFA
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
      USE YOMMUL   , ONLY : MLAT
      USE YOMFFT   , ONLY : NFFTW
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
      USE YEMGT3B  , ONLY : NLENGT3B ,NEDLST

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "sc2rdf.h"
      END INTERFACE

      REAL ZGT0F(NPROMAG,NGT0)
      REAL ZGT0 (NDLON,NGT0)
      REAL ZGT1F(NPROMAG,NGT1)
      REAL ZGT1 (NDLON ,NGT1)

      REAL PWORK (NDLSUR*NFFTW*NFFTCR)
      CHARACTER*9 CLCONF

      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' == ELSWA3 == ARPEGE ALADIN COUPLING SET-UP'
      WRITE (NULOUT,*) ' '
      WRITE (NULOUT,*) ' EXPECTED LENGTH = ',NEDLST*(NG3D3*NFLEVG+
     & NG2D3)
      WRITE (NULOUT,*) ' NLENGT3B/2 = ',NLENGT3B/2
      WRITE (NULOUT,*) ' '
!*
!---------------------------------------------------------------------
!     1.- INITIALIZE INTERMEDIATE FOURIER SPACE STATE VARIABLE

      KWORK=NDLSUR*NFFTW*NFFTCR

      IF ( NCONF.NE.701 ) THEN
        CLCONF(3:3) = 'A'
        LLDERR=.TRUE. 
      ELSE
        LLDERR=.FALSE.
        CLCONF(3:3) = '1'
      ENDIF

      CALL ELINVH(CLCONF(3:3))
!*
!     LOOP ON PACKETS
!     ----------------
      MLAT=NDGSA-1

!*       1.2   LOOP CONTROL
 120  CONTINUE
      IMLAT=INCINT(MLAT,1)
      ZGT0F(:,:)=0.
      ZGT1F(:,:)=0.


!     ------------------------------------------------------------------

!*       2.    READ IN FOURIER DATA (AND UPPER AIR GRIDPOINT).
!              -----------------------------------------------

      IF (IMLAT.LE.NSLBR) THEN

!*       3.1   COMPUTE ADRESSES

        IF (NSLBCT(3,IMLAT) .EQ. 1) THEN

          IF ( NCONF.NE.701 ) THEN
            CALL SC2CGAP(IVORT0,IDIVT0,IUT0,IVT0,IUT0L,IVT0L
     &       ,IHVT0,ITT0,IQT0,IO3T0,ILT0,IIT0,ISPD0,ISVD0
     &       ,IHVT0L,ITT0L,IQT0L,IO3T0L,ILT0L,IIT0L,ISPD0L,ISVD0L
     &       ,IHVT0M,ITT0M,IQT0M,IO3T0M,ILT0M,IIT0M,ISPD0M,ISVD0M
     &       ,ISVT0,ISVT0L,ISVT0M,ISPT0,ISPT0L,ISPT0M,IEVT0,IAT0,INUL
     &       ,INUL,INUL,IFLDSGT0,IFLDSFLT,LLDERR,.FALSE.,.FALSE.,1
     &       ,NFLEVG)
          ELSE
            CALL SC2CGAP(IVORT1,IDIVT1,IUT1,IVT1,IUT1L,IVT1L
     &       ,IHVT1,ITT1,IQT1,IO3T1,ILT1,IIT1,ISPD1,ISVD1
     &       ,IHVT1L,ITT1L,IQT1L,IO3T1L,ILT1L,IIT1L,ISPD1L,ISVD1L
     &       ,IHVT1M,ITT1M,IQT1M,IO3T1M,ILT1M,IIT1M,ISPD1M,ISVD1M
     &       ,ISVT1,ISVT1L,ISVT1M,ISPT1,ISPT1L,ISPT1M,INUL,IAT1,INUL
     &       ,INUL,INUL,IFLDSGT1,IFLDSFLT,LLDERR,.FALSE.,.FALSE.,1
     &       ,NFLEVG)
          ENDIF
        ENDIF
      ENDIF
!dd   for LMESSP is not taken into account ISTRIDE, it is supposed
!dd   to be 2*IFLDSFLT, so IFLDSFLT must be increased in the case
!dd   of LRUBC, because GT0BUF has longer stride
      IF (NSLBCT(4,IMLAT) .EQ. 1) THEN
!ms
        KSTROW=MAX(1,NSLBCT(1,IMLAT))
        KENDROW=MIN(NDGL,NSLBCT(2,IMLAT))
!ms
        IF ( NCONF.NE.701 ) THEN
          IF (CLCONF(3:3).EQ.'A') THEN
            ILENB=NBLIOIFD
          ELSE
            ILENB=NBLIOIFB
          ENDIF
          IF(LADER.AND.LLDERR) THEN
            ISTRIDE=NUBLITD
          ELSE
            ISTRIDE=NUBLITB
          ENDIF
          IF (LRUBC.AND.LMESSP) THEN
            IFLDSFLT=IFLDSFLT+1
          ENDIF
          CALL SC2RDF(LIOFOU1, KSTROW, KENDROW, IFLDSFLT, NSTAGT0B
     &     ,ILENB, NIOFOU1, GT0BUF, NLENGT0B,ZGT0F, ISTRIDE)

!*  EW DERIVATIVES AND INVERSE FOURIER TRANSFORM

          CALL ESC2XD(KSTROW,KENDROW,LLDERR
     &     ,ZGT0F(1,IUT0),ZGT0F(1,IVT0),ZGT0F(1,IHVT0)
     &     ,ZGT0F(1,ISVT0),ZGT0F(1,ISPT0),ZGT0F(1,IUT0L)
     &     ,ZGT0F(1,IVT0L),ZGT0F(1,IHVT0L),ZGT0F(1,ISVT0L)
     &     ,ZGT0F(1,ISPT0L))
          CALL FTINV(KSTROW,KENDROW,ZGT0F,PWORK,KWORK,IFLDSGT0)
        ELSE
          ILENB=NBLIODFA
          IF(LADER.AND.LLDERR) THEN
            ISTRIDE=NUBLITD
          ELSE
            ISTRIDE=NUBLITB
          ENDIF
          CALL SC2RDF(LIOFOU1, KSTROW, KENDROW, IFLDSFLT, NSTAGT0B
     &     ,ILENB, NIOFOU1, GT0BUF, NLENGT0B,ZGT1F, ISTRIDE)

!*  JUST INVERSE FOURIER TRANSFORM IN THE CASE OF CANARI.

          CALL ESC2XD(KSTROW,KENDROW,LLDERR
     &     ,ZGT1F(1,IUT1),ZGT1F(1,IVT1),ZGT1F(1,IHVT1)
     &     ,ZGT1F(1,ISVT1),ZGT1F(1,ISPT1)
     &     ,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
          CALL FTINV(KSTROW,KENDROW,ZGT1F,PWORK,KWORK,IFLDSGT1)
        ENDIF
      ENDIF

!        4.  TRANSFER OF E+I AREA OF ZGT0 TO GT3BUF ARRAY OF THIS PACKET
!            ---------------------------------------------------------

      IF ( NCONF.NE.701 ) THEN

        DO JGL=KSTROW,KENDROW
          IST = NCIST(JGL)
          IEND = NCIEND(JGL)
          ZGT0(1:IEND-IST+1,:)=ZGT0F(IST:IEND,:)
          CALL EPAK3W(ZGT0,NDLON,IFLDSGT0,JGL,KBEG)
        ENDDO

      ELSE
        DO JGL=KSTROW,KENDROW
          IST = NCIST(JGL)
          IEND = NCIEND(JGL)
          ZGT1(1:IEND-IST+1,:)=ZGT1F(IST:IEND,:)
          CALL EPAK3W(ZGT1,NDLON,IFLDSGT1,JGL,KBEG)
        ENDDO

      ENDIF

!*       9.2   LOOP BACK

      IF (IMLAT.LT.NSLBR) THEN
        GOTO 120
      ENDIF

      IF (LMESSP.AND.ALLOCATED(GT0BUF)) DEALLOCATE(GT0BUF)

      RETURN
      END SUBROUTINE ELSWA3
