      SUBROUTINE RDCMADDR(KUNIT,CDUNIT
     & ,KDDR1,PDDR1,CDDR1,KDDR2,PDDR2,CDDR2)

!*    PURPOSE : READ CMA DDRS, SPLIT AND CONVERT THEM
!     -------


!**   METHOD
!     ------

!      READ DDRS. CALL CONVERSION ROUTINES.

!**   INTERFACE
!     ---------

!     CALL RDCMADDR(...)
!        WHERE KUNIT  : OBS. (CMA) ARRAY FILE NUMBER
!              CDUNIT : CMA FILE NAME
!              KDDR1  : INTEGER   PART OF FIRST DDR 
!              PDDR1  : REAL      PART OF FIRST DDR 
!              CDDR1  : CHARACTER PART OF FIRST DDR 
!              KDDR2  : INTEGER   PART OF SECOND DDR 
!              PDDR2  : REAL      PART OF SECOND DDR 
!              CDDR2  : CHARACTER PART OF SECOND DDR 


!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!
!        S. Saarinen   14/11/97 : Support for the new CMA I/O-library


!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMDDR , ONLY : NLENCD1  ,NLEND1I  ,NLEND1R  ,NLEND1C  ,
     &            NLENCD2  ,NLEND2I  ,NLEND2R  ,NLEND2C
      USE YOMCT0B  , ONLY : LECMWF
      USE yommp    , ONLY : LOCKIO

      IMPLICIT LOGICAL(L)
      CHARACTER*(*) CDUNIT
      REAL     ,INTENT(OUT) :: PDDR1(NLEND1R),PDDR2(NLEND2R)
      INTEGER  ,INTENT(OUT) :: KDDR1(NLEND1I),KDDR2(NLEND2I)
      CHARACTER (LEN=NLEND1C),INTENT(OUT) :: CDDR1
      CHARACTER (LEN=NLEND2C),INTENT(OUT) :: CDDR2
      REAL ZDDRS(NLENCD1+NLENCD2)

!     -----------------------------------------------------------

!*      1.    READ AND SPLIT DDRS
!             -------------------

!*      1.1    READ DDRS       

      IWHAT = 0
      ILENDDRS = NLENCD1+NLENCD2

      if (LECMWF) then
         CALL CMA_GET_DDRS(KUNIT,ZDDRS,ILENDDRS,IRET)
      else
         if (LOCKIO) call mpe_lock  (0,iretlock)
         CALL oldCMA_READ(KUNIT,ZDDRS,ILENDDRS,IWHAT,IRET)
         if (LOCKIO) call mpe_unlock(0,iretlock)
      endif

      IF(IRET.NE.ILENDDRS) THEN
        WRITE(NULOUT,'(3A,I8,A,I8)')
     &   ' RDCMADDR : PROBLEM READING CMAFILE ',
     &   CDUNIT,' IRET=',IRET ,' ILENDDRS=',ILENDDRS
        CALL ABOR1('RDCMADDR: ABOR1 CALLED')
      ENDIF

!*      1.2   GET INTEGER SECTIONS OF DDRS

      CALL RTOI(ZDDRS(1)        ,KDDR1,NLEND1I)
      CALL RTOI(ZDDRS(1+NLENCD1),KDDR2,NLEND2I)

!*      1.3   GET REAL SECTIONS OF DDRS

      DO J=1,NLEND1R
        PDDR1(J)=ZDDRS(NLEND1I+J)
      ENDDO        
      DO J=1,NLEND2R
        PDDR2(J)=ZDDRS(NLENCD1+NLEND2I+J)
      ENDDO        

!*      1.4   GET CHARACTER SECTIONS OF DDRS

      CALL RTOC(ZDDRS(1+NLEND1I+NLEND1R)        ,CDDR1,NLEND1C)
      CALL RTOC(ZDDRS(1+NLENCD1+NLEND2I+NLEND2R),CDDR2,NLEND2C)

!     -----------------------------------------------------------

      RETURN
      END SUBROUTINE RDCMADDR
