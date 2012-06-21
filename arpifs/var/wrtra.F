      SUBROUTINE WRTRA(CDCONF)

!**** *WRTRA*  - writes out the trajectory of the model

!     Purpose.
!     --------
!     Write out the trajectory

!**   Interface.
!     ----------
!        *CALL* *WRTRA(CDCONF)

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
!      Modified     92-07-15  J.N Thepaut (file on rwrk)
!      Modified     93-04-20  J.N Thepaut (trajectory stored in one file)
!      Modified     93-12-10  F. Rabier (trajectory at lower truncation)
!      Modified     94-07-26  J.N Thepaut (surface fields partly written)
!      Modified     95-06-06  L. Isaksen (Reordering of spectral arrays)
!      Modified     96-01-29  M.Fisher (Use NSMAX rather than NTLMAX)
!      Modified     96-02-20  L. Isaksen (Adapted for Message Passing)
!      Modified     98-01     T. Bergot (traj. at lower trunc. : NTLMAX)
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LIOGPP   ,
     &            LIOGP5   ,LRPOLE   ,LTRAJGG  ,LOBSREF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFPASS   ,
     &            NPROMA   ,NFLSUR   ,NS3D     ,NS2D     ,NSMAX    ,
     &            NFLEVL
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVPD     ,NGP5     ,
     &            NPH0     ,NPH5
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP  ,NIOGP5   ,NPCKFGP5 ,NEXPBGP5 ,NIOTRFN
      USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR
      USE PTRGP0   , ONLY : MGP0
      USE PTRGP5   , ONLY : MGP5
      USE PTRGPD   , ONLY : MGPD     ,MVFZ0F   ,MVFALBF  ,MVFEMISF ,
     &            MVFITM   ,MVFVEG
      USE PTRGPD5  , ONLY : MGPD5
      USE YOMRINC  , ONLY : NTLPLEN  ,NTLPEC2G ,NTLMAX   ,NTLEFRE
      USE YOMVRTL  , ONLY : LTRJPR
      USE YOMLAP   , ONLY : NATLM0   ,NSPINDX
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)
      CHARACTER CLTIME*8
      CHARACTER CLUPTRA*2
      CHARACTER CLFN*128
      CHARACTER CDCONF*1
      REAL ZBUF(((NS3D*NTLPEC2G*NFLSUR+NS2D*NTLPEC2G+
     &           NTLPLEN-1)/512+1)*512)
      REAL ZGP(NPROMA,NGP)
      REAL ZGP5(NPROMA,NGP5)
      REAL ZSPA3(NFLSUR,NTLPEC2G,NS3D)
      REAL ZSPA2(NTLPEC2G,NS2D)
      INTEGER ITLPINDX(NTLEFRE)
      INTEGER LOC

      INTERFACE
#include "fillb.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       0.1   DEFINE LENGTH OF BUFFER.
!              ------------------------

      IBLEN=((NS3D*NTLPEC2G*NFLSUR+NS2D*NTLPEC2G+
     &           NTLPLEN-1)/512+1)*512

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

!*       2.    COPY AND PACK SPECTRAL DATA
!              ---------------------------

      IPACK=NPCKFTR
      IEXPB=NEXPBTR
      ISTA=1

      IF (NTLMAX.EQ.NSMAX) THEN

!  cas non troncque

        WRITE(NULOUT,*) 'WRTRA : TRAJ NON TRONCQUE'
        IWRDS=(NS3D-NFPASS)*NTLPEC2G*NFLSUR
        CALL FILLB(IWRDS,SPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NTLPEC2G
        CALL FILLB(IWRDS,SPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)

      ELSEIF (NTLMAX.LT.NSMAX) THEN

!  cas troncque

        WRITE(NULOUT,*) 'WRTRA : TRAJ TRONCQUE :',NTLMAX

        I=0
        DO JN=0,NTLMAX
          DO JM=-JN,JN
            I=I+1
            IF (JM.LT.0) THEN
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
              ZSPA3(JLEV,ITL,JVAR)=SPA3(JLEV,INM,JVAR)
            ENDDO
          ENDDO
        ENDDO

        DO JVAR=1,NS2D
          DO JNM=1,NTLEFRE
            ITL=ITLPINDX(JNM)
            INM=NSPINDX(JNM)
            ZSPA2(ITL,JVAR)=SPA2(INM,JVAR)
          ENDDO
        ENDDO

        IWRDS=(NS3D-NFPASS)*NTLPEC2G*NFLSUR
        CALL FILLB(IWRDS,ZSPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
        IWRDS=NS2D*NTLPEC2G
        CALL FILLB(IWRDS,ZSPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)

      ELSE

!  erreur

        WRITE(NULOUT,*) 'WRTRA : ABORT!! TRUNC MODEL < TRUNC TRAJ'
        WRITE(NULOUT,*) 'CAS NON PREVU! NSMAX=',NSMAX,'  NTLMAX=',NTLMAX
        CALL FLUSH(NULOUT)
        CALL ABOR1('WRTRA')
      ENDIF

!     ------------------------------------------------------------------

!*       3.    COPY AND PACK SURFACE DATA
!              ---------------------------


      IF(.NOT.LTRAJGG) THEN

!*       3.2   WRITE SURFACE GRID-POINT DATA

        IF(LIOGPP) THEN
          IMAXRECS=NDGEN-NDGSA+1
          IREADS=0
          CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM
     &     ,ZDUM,NBLIOGP)
          CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
        ENDIF
        DO JJPCT=NDGSA,NSLBR

          IF(NSLBCT(3,JJPCT).EQ.1) THEN
            IF(LRPOLE) THEN
              IGLST=MAX(0,NSLBCT(1,JJPCT))
              IGLEN=MIN(NDGL+1,NSLBCT(2,JJPCT))
            ELSE
              IGLST=MAX(1,NSLBCT(1,JJPCT))
              IGLEN=MIN(NDGL,NSLBCT(2,JJPCT))
            ENDIF
            IPCT = JJPCT
            IST  = NCIST(IGLST)
            IEND = NCIEND(IGLEN)

            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGP)
            IWRDS=NPROMA*NGPP
            CALL FILLB(IWRDS,ZGP(1,MGP0),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
            IWRDS=NPROMA*NVPD
            CALL FILLB(IWRDS,ZGP(1,MGPD),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
          ENDIF

        ENDDO
      ELSEIF((NCONF/100.EQ.1.AND..NOT.LTRJPR).OR.
     &        NCONF/100.EQ.8) THEN

!*       3.3   COPY SURFACE FIELDS
!*   WORKS ONLY AS LONG AS THE SURFACE FIELDS ARE KEPT CONSTANT
        IF(NPH0.NE.0 .AND. NPH5.NE.0) THEN
          LLPOLE=LRPOLE.AND.NDGSA.LT.0
          IF(LIOGPP) THEN
            IMAXRECS=NDGEN-NDGSA+1
            IREADS=0
            CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
            CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
          ENDIF
          IF(LIOGP5) THEN
            IMAXRECS=NDGEN-NDGSA+1
            IREADS=0
            CALL MIOBUFR(NIOGP5,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
            CALL MIOSREC(NIOGP5,IREADS,0,IMAXRECS,0,0)
          ENDIF
          DO JJPCT=NDGSA,NSLBR
            IF(NSLBCT(3,JJPCT).EQ.1) THEN
              IPCT=JJPCT
              IGL1=NSLBCT(1,IPCT)
              IGL2=NSLBCT(2,IPCT)
              IF(LLPOLE) THEN
                IGLST=MAX(0,IGL1)
                IGLEN=MIN(NDGL+1,IGL2)
              ELSE
                IGLST=MAX(1,IGL1)
                IGLEN=MIN(NDGL,IGL2)
              ENDIF
              IST  = NCIST(IGLST)
              IEND = NCIEND(IGLEN)

              CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &         GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &         IST,IEND,NPCKFGP,NEXPBGP,ZGP)

              DO JF=1,NGPP
                DO JROF=IST,IEND
                  ZGP5(JROF,JF+MGP5-1)=ZGP(JROF,JF+MGP0-1)
                ENDDO
              ENDDO
              DO JF=1,NVPD
                DO JROF=IST,IEND
                  ZGP5(JROF,JF+MGPD5-1)=ZGP(JROF,JF+MGPD-1)
                ENDDO
              ENDDO
              CALL SC2WRG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,
     &         GP5BUF,NLENGP5B,NSTAGP5B(IPCT),1,LIOGP5,
     &         IST,IEND,NPCKFGP5,NEXPBGP5,ZGP5)
            ENDIF
          ENDDO
        ENDIF
      ELSEIF(NCONF.NE.1) THEN

!*       3.4   WRITE SURFACE GRID-POINT DATA

        IF(LIOGPP) THEN
          IMAXRECS=NDGEN-NDGSA+1
          IREADS=0
          CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM
     &     ,ZDUM,NBLIOGP)
          CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
        ENDIF
        IF(LIOGP5) THEN
          IMAXRECS=NDGEN-NDGSA+1
          IREADS=0
          CALL MIOBUFR(NIOGP5,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
          CALL MIOSREC(NIOGP5,IREADS,0,IMAXRECS,0,0)
        ENDIF
        DO JJPCT=NDGSA,NSLBR

          IF(NSLBCT(3,JJPCT).EQ.1) THEN
            IF(LRPOLE) THEN
              IGLST=MAX(0,NSLBCT(1,JJPCT))
              IGLEN=MIN(NDGL+1,NSLBCT(2,JJPCT))
            ELSE
              IGLST=MAX(1,NSLBCT(1,JJPCT))
              IGLEN=MIN(NDGL,NSLBCT(2,JJPCT))
            ENDIF
            IPCT = JJPCT
            IST  = NCIST(IGLST)
            IEND = NCIEND(IGLEN)

            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &       GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &       IST,IEND,NPCKFGP,NEXPBGP,ZGP)


            IWRDS=NPROMA*NGPP
            CALL FILLB(IWRDS,ZGP(1,MGP0),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
            IWRDS=NPROMA
            CALL FILLB(IWRDS,ZGP(1,MVFZ0F),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
            IWRDS=NPROMA
            CALL FILLB(IWRDS,ZGP(1,MVFALBF),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
            IWRDS=NPROMA
            CALL FILLB(IWRDS,ZGP(1,MVFEMISF),ZBUF,IBLEN,ISTA,IPACK,
     &       IEXPB)
            IWRDS=NPROMA
            CALL FILLB(IWRDS,ZGP(1,MVFITM),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
            IWRDS=NPROMA
            CALL FILLB(IWRDS,ZGP(1,MVFVEG),ZBUF,IBLEN,ISTA,IPACK,IEXPB)
            DO JF=1,NVPD
              DO JROF=IST,IEND
                ZGP5(JROF,JF+MGPD5-1)=ZGP(JROF,JF+MGPD-1)
              ENDDO
            ENDDO

            CALL SC2WRG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,
     &       GP5BUF,NLENGP5B,NSTAGP5B(IPCT),1,LIOGP5,
     &       IST,IEND,NPCKFGP5,NEXPBGP5,ZGP5)
          ENDIF

        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       4.    WRITE TRAJECTORY
!              ----------------

      IREC=NSTEP+NITNMI+1
      ILEN=ISTA-1
      ILEN=((ILEN-1)/512+1)*512
      IB=LOC(ZBUF)
      CALL MIOWRITE(NIOTRFN,IREC,ILEN,IB,'WAIT')

!*       4.1 EXTRA WRITE OF THE REFERENCE
      IF(LOBSREF.AND.NSTEP.EQ.NSTART) THEN
        PRINT*,' WE WRITE THE SIMPLIFIED REFERENCE '
        IREC=NSTOP-NSTART+NITNMI+2
        ILEN=ISTA-1
        ILEN=((ILEN-1)/512+1)*512
        IB=LOC(ZBUF)
        CALL MIOWRITE(NIOTRFN,IREC,ILEN,IB,'WAIT')
      ENDIF

      IF (NCONF.EQ.1.AND.NSTEP.EQ.NSTOP) THEN
        CALL MIOCLOSE(NIOTRFN,'KEEP')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRTRA
