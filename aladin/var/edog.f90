      SUBROUTINE EDOG(PLON0,PLAT0,PLON1,PLAT1,PLON2,PLAT2,
     &                KDGL,KDLON,KDGUX,KDLUX,KSMAX,KMSMAX,KLEVG) 

!
!**** *EDOG*    -  check the background error covariance
!                  matrix file 
!
!     PURPOSE.
!     --------
!     
!        Aborts if there is an inconsistency between
!        model setup and file header
!
!**   INTERFACE.
!     ----------
!    
!        *CALL* *EDOG(PLON0,PLAT0,PLON1,PLAT1,PLON2,PLAT2,
!    &                KDGL,KDLON,KDGUX,KDLUX,KSMAX,KMSMAX,KLEVG) 
!
!     EXPLICIT ARGUMENTS
!     ------------------
!
!          PLON0,PLAT0              : reference point of the domain
!          PLON1,PLON2,PLAT1,PLAT2  : corners of domain from file
!          KDGL,KDLON               : dimension of extension zone from file
!          KDGUX,KDLUX              : dimension of C+I zone from file
!          KSMAX,KMSMAX             : truncation numbers from file
!          KLEVG                    : number of levels from file
!
!     METHOD.
!     -------
!
!
!     EXTERNALS.
!     ----------
!
!     REFERENCE.
!     ----------
!
!
!     AUTHOR.
!     -------
!
!        G. Gregoric GMAP/stage
!
!     MODIFICATIONS.
!     --------------
!
!  Original: 97-05-24
!  Modified: 98-06-24 : M. Siroka - change checked parameters (new Jb matrixes)
!
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGL    ,NDLON   ,NDGUX   ,NDLUX   ,
     &                      NFLEVG  ,NSMAX   ,NMSMAX 
      USE YEMGEO   , ONLY : ELON0   ,ELAT0   ,
     &                      ELON1   ,ELON2   ,ELAT1   ,ELAT2 

      IMPLICIT LOGICAL (L)

!      
      LLOK=.TRUE.
      ZEPS=0.001

!  convert degrees to radians

      ZRAD=180./(ATAN(1.)*4.)

      PLON0=PLON0/ZRAD
      PLON1=PLON1/ZRAD
      PLON2=PLON2/ZRAD
      PLAT0=PLAT0/ZRAD
      PLAT1=PLAT1/ZRAD
      PLAT2=PLAT2/ZRAD

      LLOK=( (ABS(ELON0-PLON0).LT.ZEPS).AND.
     &       (ABS(ELON1-PLON1).LT.ZEPS).AND.
     &       (ABS(ELON2-PLON2).LT.ZEPS).AND.
     &       (ABS(ELAT0-PLAT0).LT.ZEPS).AND.
     &       (ABS(ELAT1-PLAT1).LT.ZEPS).AND.
     &       (ABS(ELAT2-PLAT2).LT.ZEPS) )
!     
      IF (LLOK) THEN 
        LLOK=( (KSMAX.EQ.NSMAX).AND.(KMSMAX.EQ.NMSMAX).AND.
     &         (KLEVG.EQ.NFLEVG).AND.(KDGL.EQ.NDGL).AND.
     &         (KDLON.EQ.NDLON).AND.(KDGUX.EQ.NDGUX).AND.
     &         (KDLUX.EQ.NDLUX) )
      ENDIF
!
!!      ZEPSA=0.1
!!      ZEPSB=0.0001
!!      DO JL=1,NFLEV
!!         IF ( (ABS(DVALH(JL)-DLLVALH(JL)).GT.ZEPSA).OR.
!!     &        (ABS(DVBH(JL)-DLLVBH(JL)).GT.ZEPSB) ) LLOK=.FALSE.
!!      ENDDO
!
      IF (LLOK) THEN
        WRITE (NULOUT,*) 'EDOG -- FILE CHECKED'
      ELSE
        WRITE (NULOUT,*) '**** EDOG -- ERROR ****'
        WRITE (NULOUT,*) 
     &         'INCONSISTENCY BETWEEN MODEL AND FILE '
        WRITE (NULOUT,*) '--------------------------------------'
        WRITE (NULOUT,'(10X,5HMODEL,T30,5HFILE )') 
        WRITE (NULOUT,'(6HLAT1: ,T10,F13.8,T30,F13.8)') ELAT1,PLAT1       
        WRITE (NULOUT,'(6HLAT2: ,T10,F13.8,T30,F13.8)') ELAT2,PLAT2       
        WRITE (NULOUT,'(6HLON1: ,T10,F13.8,T30,F13.8)') ELON1,PLON1       
        WRITE (NULOUT,'(6HLON2: ,T10,F13.8,T30,F13.8)') ELON2,PLON2
        WRITE (NULOUT,'(7HNSMAX: ,T10,I4,T30,I4)') NSMAX,KSMAX
        WRITE (NULOUT,'(8HNMSMAX: ,T10,I4,T30,I4)') NMSMAX,KMSMAX
        WRITE (NULOUT,'(6HNDGL: ,T10,I4,T30,I4)') NDGL,KDGL
        WRITE (NULOUT,'(7HNDLON: ,T10,I4,T30,I4)') NDLON,KDLON
        WRITE (NULOUT,'(7HNDGUX: ,T10,I4,T30,I4)') NDGUX,KDGUX
        WRITE (NULOUT,'(7HNDLUX: ,T10,I4,T30,I4)') NDLUX,KDLUX
        WRITE (NULOUT,'(8HNFLEVG: ,T10,I4,T30,I4)') NFLEVG,KLEVG
!!        DO JL=1,NFLEV
!!         WRITE (NULOUT,'(5HVALH(,I2,2H)=,T10,F14.6,T30,F14.6)') 
!!     &          JL,DVALH(JL),DLLVALH(JL)               
!!        ENDDO
!!        DO JL=1,NFLEV
!!         WRITE (NULOUT,'(4HVBH(,I2,2H)=,T10,F13.10,T30,F13.10)') 
!!     &          JL,DVBH(JL),DLLVBH(JL)               
!!        ENDDO
        CALL ABOR1 ('ABORT CALLED BY EDOG')
      ENDIF  
!
      RETURN
      END SUBROUTINE EDOG      
