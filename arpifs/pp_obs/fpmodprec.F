      SUBROUTINE FPMODPREC(KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &                     KLENGPB,KSTAGPB,KFLDPTP,KPCKF,KEXPB,KFLD)


      USE YOMCT0   , ONLY : NPROCA   ,NPROCB   ,LELAM    ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDGSUR   ,NDGSAG   ,
     &            NDGSAL   ,NDGENG   ,NDGENL   ,NDLON    ,NDGUNG   ,
     &            NDGUXG   ,NDLUNG   ,NDLUXG   ,NDGSAFPH ,NDGENFPH ,
     &            NPROMA   ,NGPBLKS  ,NDLUNL   ,NDLUXL
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NSLBR    ,NFPWIDE  ,
     &            NLATPBF
      USE YOMMP    , ONLY : LSLSYNC  ,MYSETB   ,NSTA     ,NONL     ,
     &            NFPOFF   ,NFPEXT   ,NAFPB1   ,NFRSTLOFF,NPTRFLOFF

#ifdef DOC

!**** *FPMODPREC*  - MODIFY PRECIPITATION FIELDS FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        To modify precipitation fields before horizontal post-processing.
!        Poles rows are ignored in the post-processing.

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
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      * Calls:
!      SC2RDG,SC2WRG if DM, EXTGPF,INCGPF if not DM.
!      FPADD3P,FPWRIT,FPREAD,FPEXTPOL if DM, EXTMERB,EXTPOLB,INIPEX if not DM.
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
      REAL,ALLOCATABLE :: ZDATAI2(:,:,:)
      REAL,ALLOCATABLE :: ZDATAO(:,:)
      INTEGER,ALLOCATABLE :: IL0(:,:)
      REAL,ALLOCATABLE :: ZREAL(:,:)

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
      DO JGL=1,NDGLL
        IGLG=JGL+NFRSTLOFF	 ! global adressing for latitudes
        IGLO=JGL+NPTRFLOFF     ! global adressing for NSTA, NONL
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
          ZRATIO=FLOAT(NLOENG(MAX(IGLG-1,1)))/FLOAT(NLOENG(IGLG))
          DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
            IROF=IROF+1
            ZLON  (IROF)=FLOAT(JLON-1)*ZRATIO + 1.
            ILOTOP(IROF)=INT(ZLON(IROF))
            ZWTOP (IROF)=1.-(ZLON(IROF)-FLOAT(ILOTOP(IROF)))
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
          ZRATIO=FLOAT(NLOENG(MIN(IGLG+1,NDGLG)))/FLOAT(NLOENG(IGLG))
          DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
            IROF=IROF+1
            ZLON  (IROF)=FLOAT(JLON-1)*ZRATIO + 1.
            ILOBOT(IROF)=INT(ZLON(IROF))
            ZWBOT (IROF)=1.-(ZLON(IROF)-FLOAT(ILOBOT(IROF)))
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

!          *** Extraction by SC2RDG, then transfer data in a buffer ZDATAI.

          ALLOCATE(ZDATAI(NPROMA,INF,IFPB1))
          ALLOCATE(ZGPP(NPROMA,KFLD))
          IST=1
          IPCT=NLATPBF(1)
          DO JKGLO=1,NGPTOT,NPROMA

            IBL=(JKGLO-1)/NPROMA+1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

            CALL SC2RDG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT)+(JKGLO-IST)*KFLD,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              IFLDPTP=KFLDPTP(JF+IBF-1)
              DO JROF=IST,IEND
                ZDATAI(JROF,JF,IBL)=ZGPP(JROF,IFLDPTP)
              ENDDO
            ENDDO

          ENDDO          

!          *** Complete buffer for extra-longitudes and transfer data in a 
!              buffer ZDATAI2 (call to FPADD3P), compute halo (call to FPREAD 
!              and FPWRIT) and extra-polar latitudes (call to FPEXTPOL).

          DEALLOCATE(ZGPP)
          ALLOCATE(ZDATAI2(NAFPB1,INF,1))

          CALL FPADD3P(INF,ZDATAI,ZDATAI2)
          DO JROC=1,NPROCA*NPROCB
            CALL FPWRIT(JROC,INF,ZDATAI2)
            IF (LSLSYNC) CALL FPREAD(JROC,INF,ZDATAI2)
          ENDDO
          IF (.NOT.LSLSYNC) THEN
            DO JROC=1,NPROCA*NPROCB
              CALL FPREAD(JROC,INF,ZDATAI2)
            ENDDO
          ENDIF
          CALL FPEXTPOL(INF,ZDATAI2,ZPARFP1)

          DEALLOCATE(ZDATAI)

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
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT)+(JKGLO-IST)*KFLD,LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              IFLDPTP=KFLDPTP(JF+IBF-1)
              DO JROF=IST,IEND
                ZGPP(JROF,IFLDPTP)=ZDATAO(JKGLO-1+JROF,JF)
              ENDDO
            ENDDO

            CALL SC2WRG(NPROMA,IPCT,KFLD,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IPCT)+(JKGLO-IST)*KFLD,LDIOGP,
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

          ALLOCATE(ZREAL(NDLON*(NDGLG+2),INF))

          CALL EXTGPF(INF,KFLD,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB,KFLDPTP,IBF,KPCKF,KEXPB,ZREAL)

          ALLOCATE(ZDATAI(NPROMA,INF,IFPB1))

          IF (LELAM) THEN
            INCR =0
          ELSE
            IF (NDGSUR.GT.0) THEN
              INCR=NLOENG(0)
            ELSE
              INCR=NLOENG(1)
            ENDIF
          ENDIF
          DO JF=1,INF
            IROF=INCR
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

            CALL INIPEX(JGL,.FALSE.,NDGLG,NDGSUR,IX,IY)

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

            CALL INIPEX(JGL,.FALSE.,NDGLG,NDGSUR,IX,IY)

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
              ZREAL(JGPTOT+INCR,JF)=ZDATAO(JGPTOT,JF)
            ENDDO

          ENDDO

          DEALLOCATE(ZDATAO)

          CALL INCGPF(INF,KFLD,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB,KFLDPTP,IBF,KPCKF,KEXPB,ZREAL)

          DEALLOCATE(ZREAL)

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPMODPREC
