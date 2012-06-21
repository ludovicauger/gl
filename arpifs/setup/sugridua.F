      SUBROUTINE SUGRIDUA

!**** *SUGRIDUA*  - Initialize the upper air grid-point fields from FA

!     Purpose.
!     --------
!           Initialize the upper air gridpoint fields of the model
!           from FA file.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDUA

!        Explicit arguments :  None
!        ------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------


!     Author.
!     -------
!        Eric Bazile *Meteo-France*

!     Modifications.
!     --------------
!        Original : 95-01-12
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NFLEVG   ,NPROMA   ,NFGPUA   ,LGPUA    ,
     &            LGPQ     ,LGPL     ,LGPI     ,LGPA
      USE YOMCT0   , ONLY : LIOGPUA
      USE YOMCT3   , ONLY : LGPQINSP
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
      USE YOMIOS   , ONLY : NIOGPUA  ,NPCKFGU  ,NEXPBGU
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB

      IMPLICIT LOGICAL (L)



!     * Remark: the actual useful dimension for ZFPDGG is NGPTOTG.
!       NDLON*(NDGL+2) is currently let for consistency with subroutine
!       GRIBEX.
!     REAL ZFPDGG(NDLON*(NDGL+2))
      REAL ZREAL(0:NDLSM,NDGSA:NDGEN)
      INTEGER IGRIG(NDLON*NDGL)
      INTEGER   ISEC0(2),ISEC1(25),ISEC2(22+(NDGEN-NDGSA+1)),
     &          ISEC3(2),ISEC4(42)
      REAL      ZSEC2(10+2*(NFLEVG+1)),ZSEC3(2)
      CHARACTER CLFN*16
      REAL,TARGET  :: ZGPUA(NPROMA,NFGPUA)
      REAL,POINTER :: ZQT0 (:,:)
      REAL,POINTER :: ZLT0 (:,:)
      REAL,POINTER :: ZIT0 (:,:)
      REAL,POINTER :: ZAT0 (:,:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ IN GRID-POINT FIELDS FROM GRIB DATA.
!              -----------------------------------------

      LLFIRST = .TRUE.
      LLEND   = .FALSE.
      LLEXIST = .FALSE.


!*       1.1   OPEN FILE.

!     WRITE(UNIT=NULOUT,FMT='(A)')
!    S  ' READ UPPER AIR GRIDPOINT FIELDS FROM GRIB '
!     CLFN=CFNIGG(1:12)//'UA'
!     WRITE(UNIT=NULOUT,FMT='(A,A)')
!    S    ' INITIAL DATA TO BE READ FROM FILE ',CLFN
!     INQUIRE(FILE=CLFN,EXIST=LLEXIST)
!     IF(LLEXIST) THEN
!        OPEN(UNIT=NINIGG,FORM='UNFORMATTED',FILE=CLFN)
!     ELSE
!        WRITE(UNIT=NULOUT,FMT='(A,A,A)')
!    S    ' FILE ',CLFN,' DOES NOT EXIST '
!     ENDIF
!*       1.2   READ AND DECODE NEXT FIELD.
!120  CONTINUE

      ILENGG=NDLON*NDGL
      ILENV=2*(NFLEVG+1)
      IFIELDS=0
!     IF(LLEXIST) THEN
!        BUFFER IN(NINIGG,0) (IGRIG(1),IGRIG(ILENGG))
!        ZUNIT=UNIT(NINIGG)
!        IF(ZUNIT.EQ.0.0) THEN
!           LLEND=.TRUE.
!        ENDIF
!        IF(.NOT.LLEND) THEN
!           ILONG=LENGTH(NINIGG)
!           CALL GRIBEX(ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,
!    1       ZFPDGG,ILENGG,IGRIG,ILONG,IWORD,'D',IERR)
!           IPARAM=ISEC1(6)
!           ILEVTY=ISEC1(7)
!           ILEVEL=ISEC1(8)
!           IREPRT=ISEC2(1)

!*       1.3    CHECK PARAMETERS.

!130        CONTINUE
!           IF(IREPRT.NE.4) THEN
!              WRITE(NULOUT,*) ' DATA REPRESENTATION TYPE ' ,IREPRT
!              CALL ABOR1('SUGRIDUA: ABOR1 CALLED')
!           ENDIF
!           IF(ILEVEL.LT.1.OR.ILEVEL.GT.NFLEVG) THEN
!              WRITE(NULOUT,*) ' FUNNY LEVEL ' ,ILEVEL
!              CALL ABOR1('SUGRIDUA: ABOR1 CALLED')
!           ENDIF
!           IF(ISEC2(10).NE.NDGNH) THEN
!              WRITE(NULOUT,*) ' RESOLUTION OF MODEL ',NDGNH
!    S                        ,' ,OF INITIAL DATA ',ISEC2(10)
!              CALL ABOR1('SUGRIDUA: ABOR1 CALLED')
!           ENDIF

!           IF(NHTYP.NE.0) THEN
!              DO 132 JGL=1,NDGL
!              IF(NLOEN(JGL).NE.ISEC2(22+JGL)) THEN
!                 WRITE(NULOUT,*) ' INCONSISTENT REDUCED GRID'
!                 WRITE(NULOUT,*) ' IN MODEL ',(NLOEN(J),J=1,NDGL)
!                 WRITE(NULOUT,*) ' IN FILE  ',(ISEC2(22+J),J=1,NDGL)
!                 CALL ABOR1('SUGRIDUA: ABOR1 CALLED')
!              ENDIF
!132           CONTINUE
!           ENDIF
!           LLQ  = IPARAM.EQ.NGRBQ
!           LLL  = IPARAM.EQ.NGRBCLWC
!           LLI  = IPARAM.EQ.NGRBCIWC
!           LLA  = IPARAM.EQ.NGRBCC

!*         1.4  COPY TO LON-LAT FORMAT
!140        CONTINUE
!           IND=0
!           DO 144 JGL=1,NDGL
!           DO 142 JL=1,NLOEN(JGL)
!           ZREAL(JL,JGL)=ZFPDGG(IND+JL)
!142        CONTINUE
!           IND=IND+NLOEN(JGL)
!144        CONTINUE
!           DO 146 JGL=1,NDGL
!           ZREAL(0,JGL)            = ZREAL(NLOEN(JGL),JGL)
!           ZREAL(NLOEN(JGL)+1,JGL) = ZREAL(1,JGL)
!           ZREAL(NLOEN(JGL)+2,JGL) = ZREAL(2,JGL)
!146        CONTINUE
!        ENDIF
!     ENDIF

!     ------------------------------------------------------------------

!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            ------------------------------------

!200  CONTINUE

!*       2.1  OPEN WORK FILE
      IF(.NOT.LLEND) THEN
        IF(LIOGPUA) THEN
          IMAXRECS=NDGEN-NDGSA+1
          IREADS=0
          IDUM=1
          CALL MIOBUFR(NIOGPUA,IDUM,ZDUM,ZDUM,IDUM)
          CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
        ENDIF

!*       2.2  READ WORK FILE
        CALL TSKVAL(ITASK,IGPTSK)
        DO JJPCT=NDGSA,NSLBR
          IF (NSLBCT(3,JJPCT) .EQ. 1 .AND. LGPUA) THEN
            ISTROW  = MAX(1,NSLBCT(1,JJPCT))
            IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
            IST    = NCIST(ISTROW)
            IEND   = NCIEND(IENDROW)
            IPCT   = JJPCT
            LLREAD = .NOT.LLFIRST.OR.LGPQINSP
            IF(LLREAD) THEN
              CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &         GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &         IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
            ENDIF
            IPT = 0
            IF (LGPQ) THEN
              ZQT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
              IPT  = IPT +NFLEVG
            ENDIF   
            IF (LGPL) THEN
              ZLT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
              IPT  = IPT +NFLEVG
            ENDIF   
            IF (LGPI) THEN
              ZIT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
              IPT  = IPT +NFLEVG
            ENDIF   
            IF (LGPA) THEN
              ZAT0 => ZGPUA(1:NPROMA,IPT+1:IPT+NFLEVG)
              IPT  = IPT +NFLEVG
            ENDIF   
            IF(LLFIRST) THEN
              DO JLEV=1,NFLEVG
                DO JROF=IST,IEND
                  IF(LGPQ.AND..NOT.LGPQINSP ) THEN
                    ZQT0(JROF,JLEV) = 0.0
                  ENDIF   
                  IF(LGPL ) THEN
                    ZLT0(JROF,JLEV) = 0.0
                  ENDIF   
                  IF(LGPI ) THEN
                    ZIT0(JROF,JLEV) = 0.0
                  ENDIF   
                  IF(LGPA) THEN
                    ZAT0(JROF,JLEV) = 0.0
                  ENDIF
                ENDDO
              ENDDO
            ENDIF              
         

!*       2.3   COPY DATA INTO WORKFILE
!           IF(LLEXIST) THEN
!              IROF = NSTABUF(ISTROW)-1
!              DO 232 JGL =ISTROW,IENDROW
!              DO 232 JLON=0,NLOEN(JGL)+2
!              IROF = IROF+1
!               IF(LLQ) THEN
!                 ZQT0(IROF,ILEVEL) = ZREAL(JLON,JGL)
!              ELSEIF(LLL) THEN   
!                 ZLT0(IROF,ILEVEL) = ZREAL(JLON,JGL)
!              ELSEIF(LLI) THEN   
!                 ZIT0(IROF,ILEVEL) = ZREAL(JLON,JGL)
!              ELSEIF(LLA) THEN   
!                 ZAT0(IROF,ILEVEL) = ZREAL(JLON,JGL)
!              ENDIF   
!232           CONTINUE
!           ENDIF

!*       2.4  WRITE WORK FILE
            CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &       GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &       IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)

          ENDIF
 

!*       2.5  END OF LOOP OVER PACKETS
        ENDDO
      ENDIF
      LLFIRST=.FALSE.


!*       2.6  GO BACK AND READ ONE OTHER FIELD
!     IF(LLEXIST.AND..NOT.LLEND) THEN
!        GO TO 120
!     ENDIF

!*       2.7    CLOSE FILE
!     IF(LLEXIST) THEN
!        CLOSE(UNIT=NINIGG)
!     ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRIDUA
