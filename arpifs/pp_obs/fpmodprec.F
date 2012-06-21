      SUBROUTINE FPMODPREC(KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &                     KLENGPB,KSTAGPB,KFLDPTP,KPCKF,KEXPB,KFLD)


      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,
     &            NDGSAL   ,NDGENG   ,NDGENL   ,NDLON    ,NDGUNG   ,
     &            NDGUXG   ,NDLUNG   ,NDLUXG   ,NDGSAFPH ,NDGENFPH ,
     &            NPROMA   ,NGPBLKS  ,NDLUNL   ,NDLUXL
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NSLBR    ,NFPWIDE  ,
     &            NLATPBF
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,
     &            NLSTLAT  ,MYSETA   ,
     &            NFPSTA   ,NFPONL   ,NFPOFF   ,NFPEXT   ,NAFPB1   ,
     &            NFRSTLOFF,NPTRFLOFF,NFPCOMM  ,
     &            NFPPROCS ,NFPMPBUFSZ,NFPRPT  ,NFPSPT   ,
     &            NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,
     &            NFPCORE

#ifdef DOC

!**** *FPMODPREC*  - MODIFY PRECIPITATION FIELDS FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        To modify precipitation fields before horizontal post-processing.

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODPREC*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,KPCKF,KEXPB,KFLD 
!         are DM-global.
!        Variables PGPBUF,KLENGPB,KSTAGPB,KFLDPTP are DM-local.

!        INPUT:
!        KGP       - number of fields to modify
!        KIOGP     - MIO file reference number
!        KIOBFGP   - number of buffers for IO
!        KBLIOGP   - buffer length for IO
!        LDIOGP    - .TRUE. for real IO
!        KLENGPB   - length of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        KFLDPTP   - array of field pointers for extraction
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing
!        KFLD      - number of fields in array/workfile

!        INPUT/OUTPUT:
!        PGPBUF    - memory buffer (used in case of no real IO)

!        IMPLICIT ARGUMENTS
!        --------------------
!        See above 'use yom...'.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      * Calls:
!      SC2RDG,SC2WRG if DM, EXTGPF,INCGPF if not DM.
!      SLCOMM,SLEXTPOL if DM, EXTMERB,EXTPOLB,INIPEX if not DM.
!      FPSCAW2,FPOLIS.
!      * Is called by FPMODCFU and FPMODXFU.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-08-06
!        K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!        R. El Khatib 98-01-12 : Fullpos Aladin DM
!        R. El Khatib 98-02-06 : Several changes.
!        K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!          relative to the halo.
!          - call to FPEXTPOL replaced by call to SLEXTPOL.
!          - call to FPREAD+FPWRIT replaced by call to SLCOMM.
!          - call to FPADD3P replaced by a simple memory transfer.
!        R. El Khatib 98-07-24 : enable LSPLIT=.TRUE.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - INIPEX looses one argument.
!         - for SM INCR is now zero: of course ZREAL does not contain any
!           polar value and non polar values are stored in the elements
!           1 to NGPTOTG.
!        R. El Khatib 98-12-15 : cleanups
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      PARAMETER(JPMAXFL=4)

      INTEGER,INTENT(IN)     :: KGP,KIOGP,KIOBFGP,KBLIOGP,KLENGPB,KEXPB
      INTEGER,INTENT(IN)     :: KFLD, KPCKF
      INTEGER,INTENT(IN)     :: KFLDPTP(KFLD),KSTAGPB(NDGSAG:NDGENG)
      LOGICAL,INTENT(IN)     :: LDIOGP
      REAL   ,INTENT(INOUT)  :: PGPBUF(KLENGPB)


      INTEGER IIBUFP(NDGSAFPH:NDGENFPH), ISTALAT(NDGSAFPH:NDGENFPH)
      INTEGER INBTOPG(NDGLG), INBBOTG(NDGLG)
      INTEGER ILAT(NGPTOT), ILON(NGPTOT), ILOTOP(NGPTOT), ILOBOT(NGPTOT)
      REAL ZLON(NGPTOT), ZWTOP(NGPTOT), ZWBOT(NGPTOT)
      REAL ZPARFP1(JPMAXFL)

      REAL,ALLOCATABLE :: ZGPP(:,:)
      REAL,ALLOCATABLE :: ZDATAI(:,:,:)
      REAL,ALLOCATABLE :: ZDATAI2(:,:)
      REAL,ALLOCATABLE :: ZDATAO(:,:)
      INTEGER,ALLOCATABLE :: IL0(:,:)
      REAL,ALLOCATABLE :: ZREAL(:,:),ZREEL(:,:)

      INTEGER, PARAMETER :: JPKZ = KIND(ZLON)

!     INBTOPG: number of neighbour points on top for each latitude (global array)
!     INBBOTG: number of neighbour points on bottom for each latitude(global array)  
!     ILOTOP : local longitude index of nearest top left point
!     ILOBOT : local longitude index of nearest bottom left point
!     IWTOP  : weight of nearest top left point
!     IWBOT  : weight of nearest bottom left point
!     ZLON   : (work array) longitude abcissa (real) 
!               of the current point on top (bottom) row 
!     ILAT   : current local latitude index
!     ILON   : current local longitude index

      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE            
!     ------------------------------------------------------------------

!*       1. FIND NEIGHBOUR POINTS
!           ---------------------

      INBTOPG(1)=1
      DO JGL=2,NDGLG
        IF (NLOENG(JGL-1).EQ.NLOENG(JGL)) THEN
          INBTOPG(JGL)=1
        ELSE
          INBTOPG(JGL)=2
        ENDIF
      ENDDO
      DO JGL=1,NDGLG-1
        IF (NLOENG(JGL+1).EQ.NLOENG(JGL)) THEN
          INBBOTG(JGL)=1
        ELSE
          INBBOTG(JGL)=2
        ENDIF
      ENDDO
      INBBOTG(NDGLG)=1

      IB=MYSETB
      IROF0=0
      DO JGL=1,NLSTLAT(MYSETA)-NFRSTLOFF
        IGLG=JGL+NFRSTLOFF ! global adressing for latitudes
        IGLO=JGL+NPTRFLOFF ! global adressing for NSTA, NONL... taking into account lat. splitting
        ILEN=NONL(IGLO,IB)
        IROF=IROF0
        DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
          IROF=IROF+1
          ILAT(IROF)=JGL
          ILON(IROF)=JLON
        ENDDO
        IROF=IROF0
        IF (INBTOPG(IGLG).EQ.1) THEN
          DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
            IROF=IROF+1
            ILOTOP(IROF)=JLON
            ZWTOP (IROF)=1.
          ENDDO
        ELSE
          ZRATIO=REAL(NLOENG(MAX(IGLG-1,1)),JPKZ)/
     &     REAL(NLOENG(IGLG),JPKZ)
          DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
            IROF=IROF+1
            ZLON  (IROF)=REAL(JLON-1,JPKZ)*ZRATIO + 1.
            ILOTOP(IROF)=INT(ZLON(IROF))
            ZWTOP (IROF)=1.-(ZLON(IROF)-REAL(ILOTOP(IROF),JPKZ))
          ENDDO
        ENDIF
        IROF=IROF0
        IF (INBBOTG(IGLG).EQ.1) THEN
          DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
            IROF=IROF+1
            ILOBOT(IROF)=JLON
            ZWBOT (IROF)=1.
          ENDDO
        ELSE
          ZRATIO=REAL(NLOENG(MIN(IGLG+1,NDGLG)),JPKZ)/
     &     REAL(NLOENG(IGLG),JPKZ)
          DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
            IROF=IROF+1
            ZLON  (IROF)=REAL(JLON-1,JPKZ)*ZRATIO + 1.
            ILOBOT(IROF)=INT(ZLON(IROF))
            ZWBOT (IROF)=1.-(ZLON(IROF)-REAL(ILOBOT(IROF),JPKZ))
          ENDDO
        ENDIF
        IROF0=IROF0+ILEN
      ENDDO
      IGPTOT=IROF0

!     ------------------------------------------------------------------

!*       2. FIELD MODIFICATION.
!           -------------------

      ZPARFP1(:)=1.
      IFIELDST=KGP
      IFLDSCH=JPMAXFL
      ICHUNKS=(IFIELDST-1)/IFLDSCH+1

      IF (LMESSP) THEN

        IFPB1=NGPBLKS
        DO JGLLOC=NDGSAFPH,NDGENFPH
          ISTALAT(JGLLOC)=NFPOFF(JGLLOC)
        ENDDO

        DO JCH=1,ICHUNKS

          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1

!          *** Extraction by SC2RDG, then transfer data in a buffer ZDATAI2.

          ALLOCATE(ZDATAI2(NAFPB1,INF))
          ALLOCATE(ZGPP(NPROMA,KFLD))
          IST=1
          IPCT=NLATPBF(1)
          DO JKGLO=1,NGPTOT,NPROMA

            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

            CALL SC2RDG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT),JKGLO,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              IFLDPTP=KFLDPTP(JF+IBF-1)
              DO JROF=IST,IEND
                ZDATAI2(NFPCORE(JROF+JKGLO-1),JF)=ZGPP(JROF,IFLDPTP)
              ENDDO
            ENDDO

          ENDDO          

!          *** Complete buffer for extra-longitudes and
!              compute halo (call to SLCOMM)
!              and extra-polar latitudes (call to SLEXTPOL).

          DEALLOCATE(ZGPP)
          IF (NPROC.GT.1) THEN
            CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,NFPRPT,
     &       NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,
     &       NFPCOMM,INF,ZDATAI2)
          ENDIF
          CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,
     &     INF,ZDATAI2,ZPARFP1)

!          *** Compute IL0 (call to FPSCAW2), do modification (call to FPOLIS).

          ALLOCATE(IL0(NGPTOT,0:2))
          ALLOCATE(ZDATAO(NGPTOT,INF))

          IDIM1N=1-NDLON
          IDIM1X=NDLON+NDLON
          IDIM2N=NDGSAL-NFPWIDE
          IDIM2X=NDGENL+NFPWIDE

          CALL FPSCAW2(NFRSTLOFF,
     &     LMESSP,NAFPB1,NGPTOT,1,IGPTOT,NDGSAFPH,NDGENFPH,
     &     IDIM1N,IDIM1X,IDIM2N,IDIM2X,NDLUNG,NDLUXG,NDGUNG,NDGUXG,
     &     INF,ISTALAT,NFPEXT,IIBUFP,ILOTOP,ILON,ILOBOT,ILAT,IL0)

          DO JF=1,INF

            IADD=NAFPB1*(JF-1)
            IPKTBUF=1
            CALL FPOLIS(JF,IADD,NAFPB1,1,IGPTOT,ZDATAO,ZWTOP,ZWBOT,
     &       ZDATAI2,IL0,INF,NGPTOT,INF,IPKTBUF)

          ENDDO

!          *** Store modified field ZDATAO in ZGPP
!              then save ZGPP-data by SC2WRG.

          DEALLOCATE(IL0)
          DEALLOCATE(ZDATAI2)
          ALLOCATE(ZGPP(NPROMA,KFLD))
          IST=1
          IPCT=NLATPBF(1)
          DO JKGLO=1,NGPTOT,NPROMA

            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

            CALL SC2RDG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT),JKGLO,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              IFLDPTP=KFLDPTP(JF+IBF-1)
              DO JROF=IST,IEND
                ZGPP(JROF,IFLDPTP)=ZDATAO(JKGLO-1+JROF,JF)
              ENDDO
            ENDDO

            CALL SC2WRG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT),JKGLO,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)


          ENDDO
          DEALLOCATE(ZGPP)
          DEALLOCATE(ZDATAO)

        ENDDO


      ELSE

        IFPB1=NSLBR+1-NDGSAG
        DO JGL=NDGSAFPH,NDGENFPH
          ISTALAT(JGL)=NSTABUF(JGL)
        ENDDO
        DO JSLBR=NDGSAG,NSLBR
          ISTROW =NSLBCT(1,JSLBR)
          IENDROW=NSLBCT(2,JSLBR)
          IIBUFP(ISTROW:IENDROW)=JSLBR+1-NDGSAG
        ENDDO

        DO JCH=1,ICHUNKS

          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1

!          *** Extraction by EXTGPF, then transfer data in a buffer ZDATAI.

!         * ZREAL is allocated with NDLON*(NDGLG+2) for consistency with 
!           EXTGPF, but the actual useful dimension is NGPTOTG.
          ALLOCATE(ZREAL(NDLON*(NDGLG+2),INF))
          ALLOCATE(ZREEL(NGPTOT,INF))

          CALL EXTGPF(INF,KFLD,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB,KFLDPTP,IBF,KPCKF,KEXPB,ZREAL)

          ALLOCATE(ZDATAI(NPROMA,INF,IFPB1))

          DO JF=1,INF
            IROF=0
            DO JSLBR=NDGSAG,NSLBR
              ISTROW =MAX(1,NSLBCT(1,JSLBR))
              IENDROW=MIN(NDGLG,NSLBCT(2,JSLBR))
              ISLBR=JSLBR+1-NDGSAG
              DO JGL=ISTROW,IENDROW
                DO JLON=1,NLOENG(JGL)
                  IROF=IROF+1
                  ZDATAI(NSTABUF(JGL)+JLON,JF,ISLBR)=ZREAL(IROF,JF)
                ENDDO
              ENDDO
            ENDDO 
          ENDDO

!          *** Extra-latitudes and extra-polar extensions.

          DO JSLBR=NDGSAG,NSLBR
            ISTROW =MAX(1,NSLBCT(1,JSLBR))
            IENDROW=MIN(NDGLG,NSLBCT(2,JSLBR))
            CALL EXTMERB(ISTROW,IENDROW,NPROMA,INF,NDGSAG,NDGENG,
     &       NSTABUF,NLOENG,ZDATAI(1,1,JSLBR+1-NDGSAG))
          ENDDO

          DO JGL=1,NDGSUR

            CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN

              IB1=IIBUFP(IX)
              IB1Y=IIBUFP(IY)
              CALL EXTPOLB(IX,IY,NPROMA,INF,NSTABUF,NLOENG(IX),
     &         ZDATAI(1,1,IB1),ZDATAI(1,1,IB1Y),ZPARFP1)
              CALL EXTMERB(IY,IY,NPROMA,INF,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,ZDATAI(1,1,IB1Y))

            ENDIF

          ENDDO

          DO JGL=NDGLG+1-NDGSUR,NDGLG

            CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN

              IB1=IIBUFP(IX)
              IB1Y=IIBUFP(IY)
              CALL EXTPOLB(IX,IY,NPROMA,INF,NSTABUF,NLOENG(IX),
     &         ZDATAI(1,1,IB1),ZDATAI(1,1,IB1Y),ZPARFP1)
              CALL EXTMERB(IY,IY,NPROMA,INF,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,ZDATAI(1,1,IB1Y))

            ENDIF

          ENDDO

!          *** Compute IL0 (call to FPSCAW2), then modify field ZDATAI
!              and put modified field in ZDATAO (call to FPOLIS).

          ALLOCATE(IL0(NGPTOT,0:2))
          ALLOCATE(ZDATAO(NGPTOT,INF))

          IDIM1N=0
          IDIM1X=NDLON+2
          IDIM2N=NDGSAG
          IDIM2X=NDGENG

          CALL FPSCAW2(NFRSTLOFF,
     &     LMESSP,NPROMA,NGPTOT,1,IGPTOT,NDGSAFPH,NDGENFPH,
     &     IDIM1N,IDIM1X,IDIM2N,IDIM2X,NDLUNG,NDLUXG,NDGUNG,NDGUXG,
     &     INF,ISTALAT,NFPEXT,IIBUFP,ILOTOP,ILON,ILOBOT,ILAT,IL0)

          DO JF=1,INF

            IADD=NPROMA*(JF-1)
            IPKTBUF=NSLBR-NDGSAG+1
            CALL FPOLIS(JF,IADD,NPROMA,1,IGPTOT,ZDATAO,ZWTOP,ZWBOT,
     &       ZDATAI,IL0,INF,NGPTOT,INF,IPKTBUF)

          ENDDO

          DEALLOCATE(IL0)
          DEALLOCATE(ZDATAI)

!          *** Store modified field ZDATAO in ZREAL
!              then save ZREAL-data by INCGPF.

          DO JF=1,INF

            DO JGPTOT=1,NGPTOT
              ZREEL(JGPTOT,JF)=ZDATAO(JGPTOT,JF)
            ENDDO

          ENDDO

          DEALLOCATE(ZDATAO)

          CALL INCGPF(INF,KFLD,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB(NDGSAL),KFLDPTP,IBF,KPCKF,KEXPB,ZREEL)

          DEALLOCATE(ZREAL)
          DEALLOCATE(ZREEL)

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPMODPREC
