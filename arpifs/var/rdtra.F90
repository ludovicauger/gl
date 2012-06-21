SUBROUTINE RDTRA(CDCONF)

!**** *RDTRA*  - reads in the trajectory of the model

!     Purpose.
!     --------
!     Read in the trajectory

!**   Interface.
!     ----------
!        *CALL* *RDTRA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state varaibles of the model
!        --------------------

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-03-02
!        Modified : 93-04-13 L.Labbe (call of SUOROG)
!        Modified : 94-07-28 J.N. Thepaut (read of surface fields)
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 98-01    T.Bergot (traj. at lower trunc. : NTLMAX)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of code under LRPOLE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NSTART   ,NSTOP    ,LIOGP5   ,LOBSC1
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFPASS   ,&
            &NPROMA   ,NFLSUR   ,NS3D     ,NS2D     ,NSMAX    ,&
            &NFLEVL   
USE YOMDPHY  , ONLY : NGPP     ,NVPD     ,NGP5
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2    ,&
            &SP7A3    ,SP7A2    ,SP5OR
USE YOMNMIA  , ONLY : NITNMI
USE YOMVAR   , ONLY : LTRREF
USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR
USE YOMIOS   , ONLY : NBLIOGP  ,NIOBFGP  ,NIOGP5   ,NPCKFGP5 ,&
            &NEXPBGP5 ,NIOTRFN
USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NLATPBF  ,NSLBR
USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
USE YOMRINC  , ONLY : NTLPLEN  ,NTLPEC2G ,NTLMAX   ,NTLEFRE
USE PTRGP5   , ONLY : MGP5
USE PTRGPD5  , ONLY : MGPD5    ,MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,&
            &MVFITM5  ,MVFVEG5
USE YOMLUN   , ONLY : NULOUT
USE YOMLAP   , ONLY : NATLM0   ,NSPINDX


IMPLICIT NONE

CHARACTER CDCONF*1
CHARACTER CLTIME*8
CHARACTER CLUPTRA*2
CHARACTER CLFN*128
REAL_B :: ZGP5(NPROMA,NGP5)
REAL_B :: ZBUF(((NS3D*NTLPEC2G*NFLSUR+NS2D*NTLPEC2G+NTLPLEN-1)/512+1)*512)
REAL_B :: ZSPA3(NFLSUR,NTLPEC2G,NS3D)
REAL_B :: ZSPA2(NTLPEC2G,NS2D)
INTEGER_M :: ITLPINDX(NTLEFRE)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IB, IBLEN, IBUFLEN, IEND, IENDROW, IEXPB,&
             &IGPTSK, ILEN, IMAXRECS, INM, INUMB, IPACK, &
             &IPCT, IREADS, IREC, IST, ISTA, ISTROW, ITASK, &
             &ITL, IWRDS, IZBUFF, JLAT, JLEV, JM, JN, JNM, &
             &JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "emptb.h"
#include "sc2wrg.h"
END INTERFACE


!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER.
!              ------------------------

IBLEN=((NS3D*NTLPEC2G*NFLSUR+NS2D*NTLPEC2G+NTLPLEN-1)/512+1)*512

!     ------------------------------------------------------------------

!*       1.    PREPARE TRAJECTORY FILE.
!              ------------------------

IMAXRECS=NSTOP-NSTART+NITNMI+2
INUMB=1
IZBUFF=0
IBUFLEN=0
CALL MIOBUFR(NIOTRFN,INUMB,IZBUFF,IZBUFF,IBUFLEN)
CALL MIOSREC(NIOTRFN,-1,0,IMAXRECS,0,0)

!     ------------------------------------------------------------------

!*       2.    READ TRAJECTORY
!              ---------------

IREC=NSTEP+NITNMI+1
IB=LOC(ZBUF)
ILEN=0
CALL MIOREAD(NIOTRFN,IREC,ILEN,IB,'WAIT')

!     ------------------------------------------------------------------

!*       3.    COPY AND UNPACK SPECTRAL DATA
!              -----------------------------

!  3.1 init

IF (LTRREF) THEN
  SP7A3(:,:,:)=_ZERO_
  SP7A2(:,:)=_ZERO_
ELSEIF(LOBSC1) THEN
  SPA3(:,:,:)=_ZERO_
  SPA2(:,:)=0
ELSE
  SP5A3(:,:,:)=_ZERO_
  SP5A2(:,:)=_ZERO_
ENDIF

!  3.2 copy / unpack

IPACK=NPCKFTR
IEXPB=NEXPBTR
ISTA=1
IF (NTLMAX == NSMAX) THEN

!  cas non troncque

  WRITE(NULOUT,*) 'RDTRA : TRAJ NON TRONCQUE'
  IWRDS=(NS3D-NFPASS)*NTLPEC2G*NFLSUR
  IF(LTRREF) THEN
    CALL EMPTB(IWRDS,SP7A3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
  ELSEIF(LOBSC1) THEN
    CALL EMPTB(IWRDS,SPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
  ELSE
    CALL EMPTB(IWRDS,SP5A3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
  ENDIF
  IWRDS=NS2D*NTLPEC2G
  IF(LTRREF) THEN
    CALL EMPTB(IWRDS,SP7A2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
  ELSEIF(LOBSC1) THEN
    CALL EMPTB(IWRDS,SPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
  ELSE
    CALL EMPTB(IWRDS,SP5A2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
  ENDIF

ELSEIF (NTLMAX < NSMAX) THEN

!  cas troncque

  WRITE(NULOUT,*) 'RDTRA : TRAJ TRONCQUE  :',NTLMAX
  IWRDS=(NS3D-NFPASS)*NTLPEC2G*NFLSUR
  CALL EMPTB(IWRDS,ZSPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
  IWRDS=NS2D*NTLPEC2G
  CALL EMPTB(IWRDS,ZSPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)

  I=0
  DO JN=0,NTLMAX
    DO JM=-JN,JN
      I=I+1
      IF (JM < 0) THEN
        ITLPINDX(I)=NATLM0(ABS(JM))+(JN-ABS(JM))*2+1
      ELSE
        ITLPINDX(I)=NATLM0(JM)+(JN-JM)*2
      ENDIF
    ENDDO
  ENDDO

  DO JVAR=1,NS3D-NFPASS
    DO JLEV=1,NFLEVL
      DO JNM=1,NTLEFRE
        ITL=ITLPINDX(JNM)
        INM=NSPINDX(JNM)
        IF (LTRREF) THEN
          SP7A3(JLEV,INM,JVAR)=ZSPA3(JLEV,ITL,JVAR)
        ELSEIF (LOBSC1) THEN
          SPA3(JLEV,INM,JVAR)=ZSPA3(JLEV,ITL,JVAR)
        ELSE
          SP5A3(JLEV,INM,JVAR)=ZSPA3(JLEV,ITL,JVAR)
        ENDIF
      ENDDO
    ENDDO
  ENDDO

  DO JVAR=1,NS2D
    DO JNM=1,NTLEFRE
      ITL=ITLPINDX(JNM)
      INM=NSPINDX(JNM)
      IF (LTRREF) THEN
        SP7A2(INM,JVAR)=ZSPA2(ITL,JVAR)
      ELSEIF (LOBSC1) THEN
        SPA2(INM,JVAR)=ZSPA2(ITL,JVAR)
      ELSE
        SP5A2(INM,JVAR)=ZSPA2(ITL,JVAR)
      ENDIF
    ENDDO
  ENDDO

ELSE

!  erreur

  WRITE(NULOUT,*) 'RDTRA : ABORT!! TRUNC MODEL < TRUNC TRAJ'
  WRITE(NULOUT,*) 'CAS NON PREVU! NSMAX=',NSMAX,'  NTLMAX=',NTLMAX
  CALL FLUSH(NULOUT)
  CALL ABOR1('RDTRA')
ENDIF
!     ------------------------------------------------------------------

!*       4.    COPY AND PACK SURFACE DATA
!              ---------------------------


CALL TSKVAL(ITASK,IGPTSK)

!*       4.2   READ SURFACE GRID-POINT DATA

IF(LIOGP5) THEN
  IMAXRECS=NDGEN-NDGSA+1
  IREADS=0
  CALL MIOBUFR(NIOGP5,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
  CALL MIOSREC(NIOGP5,IREADS,0,IMAXRECS,0,0)
ENDIF
DO JLAT=NDGSA,NSLBR
  
  IF(NSLBCT(3,JLAT) == 1) THEN
    ISTROW=MAX(1,NSLBCT(1,JLAT))
    IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
    IPCT = NLATPBF(ISTROW)
    IST  = NCIST(ISTROW)
    IEND = NCIEND(IENDROW)

    IWRDS=NPROMA*NGPP
    CALL EMPTB(IWRDS,ZGP5(1,MGP5),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
    IWRDS=NPROMA*NVPD
    CALL EMPTB(IWRDS,ZGP5(1,MGPD5),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
    
    CALL SC2WRG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,&
     &GP5BUF,NLENGP5B,NSTAGP5B(IPCT),1,LIOGP5,&
     &IST,IEND,NPCKFGP5,NEXPBGP5,ZGP5)
  ENDIF

ENDDO


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDTRA
