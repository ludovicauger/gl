      SUBROUTINE SPEUVDM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)


!**** *SPEUVDM - Transform from spectral fields to winds in physical space - DM

!     Purpose.
!     --------

!     Compute wind from vorticity/divergence or streamfunction/
!     velocity potential.

!**   Interface.
!     ----------
!        *CALL* *SPEUVDM(PETPSI,PDIKHI,PU,PV,KFLSUR,KFIELD,KINP,LDPOLE)

!        Explicit arguments :
!        --------------------
!           PETPSI                     : vorticity/stream function (input)
!           PDIKHI                     : divergence/vel.pot.       (input)
!           PU                         : u velocity                (output)
!           PV                         : v velocity                (output)
!           KFLSUR                     : first dimension of spectral arrays
!           KFIELD                     : Number of fields
!           KINP                       : KINP=1 - input vor/div
!                                      : KINP=2 - input psi/kai
!           LDPOLE                     : true if pole point requested

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals. LEGVIN - inverse Legendre transform for winds
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE


!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01 Based on SPEUVSM

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGLL    ,NDGNH    ,NDLSUR   ,
     &            NPROMA   ,NPROMAG  ,NSMAX    ,NSPEC2   ,NTMAX    ,
     &            NLEI1    ,NLEI3    ,NLEI4    ,NUMP     ,NGPBLKS  ,
     &            LADER
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPDI
      USE YOMLEG   , ONLY : RACTHE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NFFTCR   ,NPROCA   ,NPROCB
      USE YOMFFT   , ONLY : NFFTW
      USE YOMGEM   , ONLY : NDGLU    ,NGPTOT
      USE YOMGT0B  , ONLY : NLENGT0B1,NSTAGT0B ,NLTSGTB  ,NLTSFTB
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP  ,NIOFOU1  ,NUBLITB  ,
     &            NUBLITD
      USE YOMMP    , ONLY : MYSETB

      IMPLICIT LOGICAL (L)

      REAL PETPSI(KFLSUR,NSPEC2)         , PDIKHI(KFLSUR,NSPEC2)
      REAL PU(NGPTOT,KFIELD)
      REAL PV(NGPTOT,KFIELD)

      REAL ZUBLKS(NPROMA,KFIELD,NGPBLKS)
      REAL ZVBLKS(NPROMA,KFIELD,NGPBLKS)
      REAL ZU(NPROMAG*((KFIELD-1)/NPROCB+1))
      REAL ZV(NPROMAG*((KFIELD-1)/NPROCB+1))
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZBUFU(NLENGT0B1*2*KFIELD)
      REAL ZBUFV(NLENGT0B1*2*KFIELD)
      REAL ZLEPO(0:NLEI3,NLEI4)
      REAL ZSOA(0:NLEI3,4*KFIELD)
      REAL ZAOA(0:NLEI3,4*KFIELD)
      REAL ZIA(NLEI1,8*KFIELD)
      REAL ZETPSI(KFLSUR,NSPEC2)         , ZDIKHI(KFLSUR,NSPEC2)
      REAL ZEPSNM(0:NTMAX+2)
      REAL ZLPBUF(NBLIOLP,NIOBFLP)
      REAL ZIOBUF(1,NDGL)
      INTEGER IFLD(2,NPROCB)
      INTEGER IVAR(NPROCB)
      INTEGER INUMLF(NPROCB)


      INTERFACE
#include "sc2rdf.h"
#include "trmtol.h"
#include "prfi1b.h"
#include "asre1b.h"
      END INTERFACE

!  INITIALISATION

      IF( LDPOLE )THEN
        CALL ABOR1(' SPEUVDM : LDPOLE=.TRUE. NOT SUPPORTED')
      ENDIF
      IF( KFIELD.EQ.1 )THEN
        DO JROCB=1,NPROCB-1
          INUMLF(JROCB)=0
        ENDDO
        INUMLF(NPROCB)=1
      ELSE
        IFLDPP=KFIELD/NPROCB
        IREST=KFIELD-IFLDPP*NPROCB
        DO JROCB=1,NPROCB
          IF( JROCB.LE.IREST )THEN
            INUMLF(JROCB)=IFLDPP+1
          ELSE
            INUMLF(JROCB)=IFLDPP
          ENDIF
        ENDDO
      ENDIF
      IPTR=1
      DO JROCB=1,NPROCB
        IFLD(1,JROCB)=IPTR
        IFLD(2,JROCB)=IPTR+INUMLF(JROCB)-1
        IPTR=IPTR+INUMLF(JROCB)
        IVAR(JROCB)=1
      ENDDO
      ILATFLDS=INUMLF(MYSETB)
      ICOLFLDS=KFIELD
      IWORK=NDLSUR*NFFTW*NFFTCR
      ISTROW=1
      IENDROW=NDGLL
      IZBUFLEN=NLENGT0B1*2*KFIELD


!     PREPARE THE FIELDS AND RESOLVE EQ OF POISSON

      IF (KINP.EQ.1) THEN

!    INPUT VORTICITY/DIVERGENCE.

        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          IF( IM.EQ.0 )THEN
            DO JLEV=1,ILATFLDS
              DO JN=IM,NSMAX
                ISP=NASM0(IM)+(JN-IM)*2
                ZETPSI(JLEV,ISP) = PETPSI(JLEV,ISP)
                ZDIKHI(JLEV,ISP) = PDIKHI(JLEV,ISP)
              ENDDO
            ENDDO
          ELSE
            DO JLEV=1,ILATFLDS
              DO JN=IM,NSMAX
                ISP=NASM0(IM)+(JN-IM)*2
                ZETPSI(JLEV,ISP  ) = PETPSI(JLEV,ISP  )
                ZETPSI(JLEV,ISP+1) = PETPSI(JLEV,ISP+1)
                ZDIKHI(JLEV,ISP  ) = PDIKHI(JLEV,ISP  )
                ZDIKHI(JLEV,ISP+1) = PDIKHI(JLEV,ISP+1)
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ELSEIF(KINP.EQ.2) THEN

!    INPUT STREAMFUNCTION/VELOCITY POTENTIAL.

        DO JMLOC=1,NUMP
          IM = MYMS(JMLOC)
          IF( IM.EQ.0 )THEN
            DO JLEV=1,ILATFLDS
              DO JN=IM,NSMAX
                ISP=NASM0(IM)+(JN-IM)*2
                ZETPSI(JLEV,ISP) = PETPSI(JLEV,ISP)*RLAPDI(JN)
                ZDIKHI(JLEV,ISP) = PDIKHI(JLEV,ISP)*RLAPDI(JN)
              ENDDO
            ENDDO
          ELSE
            DO JLEV=1,ILATFLDS
              DO JN=IM,NSMAX
                ISP=NASM0(IM)+(JN-IM)*2
                ZETPSI(JLEV,ISP  ) = PETPSI(JLEV,ISP  )*RLAPDI(JN)
                ZETPSI(JLEV,ISP+1) = PETPSI(JLEV,ISP+1)*RLAPDI(JN)
                ZDIKHI(JLEV,ISP  ) = PDIKHI(JLEV,ISP  )*RLAPDI(JN)
                ZDIKHI(JLEV,ISP+1) = PDIKHI(JLEV,ISP+1)*RLAPDI(JN)
              ENDDO
            ENDDO
          ENDIF
        ENDDO

      ELSE
        WRITE(NULOUT,*) ' PB KINP IN SPEUVDM ',KINP
        CALL ABOR1(' SPEUVDM : INVALID KINP ')
      ENDIF


!     COMPUTE FOURIER COMPONENTS OF THE WIND
!     LEGENDRE TRANSFORMS

      DO JMLOC=1,NUMP
        IM = MYMS(JMLOC)
!     LEGENDRE POLYNOMIALS AND EPSNM
        CALL PRLE1(IM,ZLEPO,ZLPBUF)
        CALL PREPSNM(IM,JMLOC,ZEPSNM)
!     PREPARE THE FIELDS
        CALL PRFI1B(IM,ZIA(1,   1),ZETPSI,KFLSUR,ILATFLDS)
        IDIV=2*KFIELD+1
        CALL PRFI1B(IM,ZIA(1,IDIV),ZDIKHI,KFLSUR,ILATFLDS)
!     COMPUTE U AND V IN SPECTRAL SPACE
        IVOR=1
        IDIV=2*KFIELD+1
        IU  =4*KFIELD+1
        IV  =6*KFIELD+1
        CALL VDTUV(IM,ILATFLDS,ZEPSNM,ZIA(1,IVOR),ZIA(1,IDIV),ZIA(1,IU),
     &             ZIA(1,IV))
!     INVERSE LEGENDRE TRANSFORM
        ISTA=4*KFIELD+1
        IFC=4*ILATFLDS
        CALL LEINV(IM,IFC,ZIA(1,ISTA),ZAOA,ZSOA,ZLEPO)
        LLIO=.FALSE.
        ILENB=1
!     DIVISON BY A*COS(THETA)
        ISL=NDGNH-NDGLU(IM)+1
        ISL=MAX(ISL,1)
        DO J=1,4*ILATFLDS
          DO JGL=ISL,NDGNH
            ZAOA(JGL,J)=ZAOA(JGL,J)*RACTHE(JGL)
            ZSOA(JGL,J)=ZSOA(JGL,J)*RACTHE(JGL)
          ENDDO
        ENDDO
!     ASSYMETRIC/SYMMETRIC RECOMBINATION
        IU=1
        CALL ASRE1B(LLIO,ILATFLDS,NSTAGT0B,ILENB,
     &             IZBUFLEN,IM,JMLOC,ZAOA(0,IU),ZSOA(0,IU),ZBUFU,ZIOBUF)
        IV=2*KFIELD+1
        CALL ASRE1B(LLIO,ILATFLDS,NSTAGT0B,ILENB,
     &             IZBUFLEN,IM,JMLOC,ZAOA(0,IV),ZSOA(0,IV),ZBUFV,ZIOBUF)
      ENDDO


!     TRANSPOSE FOURIER SPACE FROM PARTITIONING OVER WAVE NUMBERS
!     TO PARTITIONING OVER LATITUDES

      IF( NPROCA.GT.1 )THEN
        CALL TRMTOL(ZBUFU,IZBUFLEN,
     &              NLTSGTB,NLTSFTB,NSTAGT0B,ILATFLDS*2)
        CALL TRMTOL(ZBUFV,IZBUFLEN,
     &              NLTSGTB,NLTSFTB,NSTAGT0B,ILATFLDS*2)
      ENDIF

!     TRANSFER FOURIER DATA FROM ZBUF TO ZREEL

      LLIO=.FALSE.
      ILENB=1
      LLDERR=.FALSE.
      IF(LADER.AND.LLDERR) THEN
        ISTRIDE=NUBLITD
      ELSE
        ISTRIDE=NUBLITB
      ENDIF
      CALL SC2RDF(LLIO,ISTROW,IENDROW,ILATFLDS,NSTAGT0B,
     &            ILENB,NIOFOU1,ZBUFU,IZBUFLEN,ZU,ISTRIDE)
      CALL SC2RDF(LLIO,ISTROW,IENDROW,ILATFLDS,NSTAGT0B,
     &            ILENB,NIOFOU1,ZBUFV,IZBUFLEN,ZV,ISTRIDE)


!     INVERSE FOURIER TRANSFORMS.

      CALL FTINV(ISTROW,IENDROW,ZU,ZWORK,IWORK,ILATFLDS)
      CALL FTINV(ISTROW,IENDROW,ZV,ZWORK,IWORK,ILATFLDS)


!     TRANSPOSE THE LONGITUDINAL FFT DATA STRUCTURES TO GRID COLUMNS

      IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ICOLFLDS*NGPBLKS)
      CALL TRLTOG(ZU,ZUBLKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)
      CALL TRLTOG(ZV,ZVBLKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1)

!     Transform from (nproma,.,ngpblks) format to (ngptot,.) format
      DO JFLD=1,KFIELD
        IROF=0
        DO JK=1,NGPTOT,NPROMA
          IBLOCK=(JK-1)/NPROMA+1
          IKBEG =  JK
          IKEND=MIN(NGPTOT,JK+NPROMA-1)
          ICOUNT=0
          DO JK1=IKBEG,IKEND
            IROF=IROF+1
            ICOUNT=ICOUNT+1
            PU(IROF,JFLD)=ZUBLKS(ICOUNT,JFLD,IBLOCK)
            PV(IROF,JFLD)=ZVBLKS(ICOUNT,JFLD,IBLOCK)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE SPEUVDM
