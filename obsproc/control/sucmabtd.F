      SUBROUTINE SUCMABTD

!**** SUBROUTINE SUCMABTD - CMA OBS./CODE TYPE DEPENDENT BODY ENTRY
!                           FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        SET CMA OBS./CODE TYPE DEPENDENT BODY ENTRY FORMAT

!**   INTERFACE
!     ---------

!        CALL SUCMABTD

!        SUCMABTD IS CALLED BY SUCMAF

!     METHOD
!     ------

!        CMA OBS./CODE TYPE DEPENDENT BODY ENTRY IS SET.

!     EXTERNALS
!     ---------

!        SUCMABDTP - PACKED INFO. FORMAT

!     MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
      USE YOMCMBDY , ONLY : NCMTBLN  ,NCMTBLNI ,NCMDEV2  ,NCMSYPC  ,
     &            NCMTELID ,NCMTETII ,NCMTELTI ,NCMTELNI ,NCMPILID ,
     &            NCMPITII ,NCMPILTI ,NCMPILNI ,NCMTORB  ,NCM1DVC  ,
     &            NCMTORDE ,NCMTORBA ,NCM1DVCA ,NCMTORDEA,
     &            NCMSSRB  ,NCMS1DVC ,NCMSSRDE ,NCMSSCCF ,NCMSSCBW ,
     &            NCMSSANP ,
     &            NCMSCBAA ,NCMSCBIA ,NCMSCKP  ,
     &            NCMSCIRF ,NCMSCIRS ,NCMSCDIS
      USE YOMCOCTP , ONLY : NSYNOP   ,NSYNCT   ,NAIREP   ,NAIRCT   ,
     &            NSATOB   ,NSABCT   ,NDRIBU   ,NDRICT   ,NTEMP    ,
     &            NTEMCT   ,NPILOT   ,NPILCT   ,NSATEM   ,NSAMCT   ,
     &            NPAOB    ,NPAOCT   ,NSCATT   ,NSCACT   ,NRARAD   ,
     &            NRARCT

#include "implic.h"
!*

!        0.       PRESET
!                 ------

      DO JSET1 = 1 , NMXOTP
        DO JSET2 = 1 , NMXOCT
          NCMTBLN (JSET2,JSET1) = 0
          NCMTBLNI(JSET2,JSET1) = 0
          NCMDEV2 (JSET2,JSET1) = 0
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        1.       SYNOP
!                 -----
!                 AT THE MOMENT THERE ARE ONLY 2 ENTRIES:
!                 1. DATUM EVENTS (PART 2)
!                 2. PRESSURE CODE


!*          1.0   BODY LEN.

      DO JSET = 1 , NSYNCT
        NCMTBLN (JSET,NSYNOP) = 2
        NCMTBLNI(JSET,NSYNOP) = 2
      ENDDO

!*          1.1   INTEGER PART


!*          1.1.1 DATUM EVENTS (PART 2)

      DO JSET = 1 , NSYNCT
        NCMDEV2(JSET,NSYNOP) = 1
      ENDDO

!*          1.1.2 PRESSURE CODE

      NCMSYPC  = 2

!*          1.2   REAL PART

!*
!-----------------------------------------------------------------------

!        2.       AIREP
!                 -----
!                 AT THE MOMENT THERE IS ONLY 1 ENTRY:
!                 1. DATUM EVENTS (PART 2)


!*          2.0   BODY LEN.

      DO JSET = 1 , NAIRCT
        NCMTBLN (JSET,NAIREP) = 1
        NCMTBLNI(JSET,NAIREP) = 1
      ENDDO

!*          2.1   INTEGER PART


!*          2.1.1 DATUM EVENTS (PART 2)

      DO JSET = 1 , NAIRCT
        NCMDEV2(JSET,NAIREP) = 1
      ENDDO

!*          2.2   REAL PART

!*
!-----------------------------------------------------------------------

!        3.       SATOB
!                 -----
!                 AT THE MOMENT THERE IS ONLY 1 ENTRY:
!                 1. DATUM EVENTS (PART 2)


!*          3.0   BODY LEN.

      DO JSET = 1 , NSABCT
        NCMTBLN (JSET,NSATOB) = 1
        NCMTBLNI(JSET,NSATOB) = 1
      ENDDO

!*          3.1   INTEGER PART


!*          3.1.1  DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NSABCT
        NCMDEV2(JSET,NSATOB) = 1
      ENDDO

!*          3.2   REAL PART

!*
!-----------------------------------------------------------------------

!        4.       DRIBU
!                 -----
!                 AT THE MOMENT THERE IS ONLY 1 ENTRY:
!                 1. DATUM EVENTS (PART 2)


!*          4.0   BODY LEN.

      DO JSET = 1 , NDRICT
        NCMTBLN (JSET,NDRIBU) = 1
        NCMTBLNI(JSET,NDRIBU) = 1
      ENDDO

!*          4.1   INTEGER PART


!*          4.1.1 DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NDRICT
        NCMDEV2(JSET,NDRIBU) = 1
      ENDDO

!*          4.2   REAL PART

!*
!-----------------------------------------------------------------------

!        5.       TEMP
!                 ----
!                 AT THE MOMENT THERE ARE 5 ENTRIES:
!                 1. DATUM EVENTS (PART 2)
!                 2. LEVEL ID.
!                 3. TIME INCREMENT
!                 4. LATITUDE INCREMENT
!                 5. LONGITUDE INCREMENT  


!*          5.0   BODY LEN.

      DO JSET = 1 , NTEMCT
        NCMTBLN (JSET,NTEMP ) = 5
        NCMTBLNI(JSET,NTEMP ) = 2
      ENDDO

!*          5.1   INTEGER PART


!*          5.1.1 DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NTEMCT
        NCMDEV2(JSET,NTEMP ) = 1
      ENDDO

!*          5.1.2 LEVEL ID.

      NCMTELID = 2

!*          5.2   REAL PART


!*          5.2.1 TIME INCREMENT

      NCMTETII = 3

!*          5.2.2 LATITUDE INCREMENT

      NCMTELTI = 4

!*          5.2.3 LONGITUDE INCREMENT

      NCMTELNI = 5
!*
!-----------------------------------------------------------------------

!        6.       PILOT
!                 -----
!                 AT THE MOMENT THERE ARE 5 ENTRIES:
!                 1. DATUM EVENTS (PART 2)
!                 2. LEVEL ID.
!                 3. TIME INCREMENT
!                 4. LATITUDE INCREMENT
!                 5. LONGITUDE INCREMENT  


!*          6.0   BODY LEN.

      DO JSET = 1 , NPILCT
        NCMTBLN (JSET,NPILOT) = 5
        NCMTBLNI(JSET,NPILOT) = 2
      ENDDO

!*          6.1   INTEGER PART


!*          6.1.1 DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NPILCT
        NCMDEV2(JSET,NPILOT) = 1
      ENDDO

!*          6.1.2 LEVEL ID.

      NCMPILID = 2

!*          6.2   REAL PART


!*          6.2.1 TIME INCREMENT

      NCMPITII = 3

!*          6.2.2 LATITUDE INCREMENT

      NCMPILTI = 4

!*          6.2.3 LONGITUDE INCREMENT

      NCMPILNI = 5
!*
!-----------------------------------------------------------------------

!        7.       SATEM
!                 -----


!*          7.1   SATEM (NON-RADIANCE)
!                 AT THE MOMENT THERE IS 1 ENTRY:
!                 1. DATUM EVENTS (PART 2)
!                 HOWEVER:
!                   - IN CASE OF TOVS/ATOVS RADIANCE THERE ARE 3
!                     MORE ENTRIES:
!                     2. RADIANCE BIAS CORRECTION
!                     3. 1D VAR RADIANCE COST
!                     4. RADIANCE DEPARTURE
!                   - IN CASE OF SSMI/TRMM THERE ARE 6 MORE ENTRIES:
!                     2. RADIANCE BIAS CORRECTION
!                     3. 1D VAR RADIANCE COST
!                     4. RADIANCE DEPARTURE
!                     5. CHANNEL CENTRE FREQUENCY
!                     6. CHANNEL BAND WIDTH
!                     7. ANTENNA POLARISATION


!*          7.1.1 BODY LEN.

      DO JSET = 1 , NSAMCT
        NCMTBLN (JSET,NSATEM) = 1
        NCMTBLNI(JSET,NSATEM) = 1
      ENDDO

!*          7.1.2 INTEGER PART


!*          7.1.2.1 DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NSAMCT
        NCMDEV2(JSET,NSATEM) = 1
      ENDDO

!*          7.1.3 REAL PART


!*          7.2   SATEM (TOVS RADIANCE)
!                 AT THE MOMENT THERE ARE 4 ENTRIES:
!                 1. DATUM EVENTS (PART 2)
!                 2. RADIANCE BIAS CORRECTION
!                 3. 1D VAR RADIANCE COST
!                 4. RADIANCE DEPARTURE


!*          7.2.1 BODY LEN.

      NCMTBLN (   9,NSATEM) = 4
      NCMTBLNI(   9,NSATEM) = 1
      NCMTBLN (  10,NSATEM) = 4
      NCMTBLNI(  10,NSATEM) = 1

!*          7.2.2 INTEGER PART


!*          7.2.2.1 DATUM EVENTS (PART 2) WORD POSITION 

      NCMDEV2(   9,NSATEM) = 1
      NCMDEV2(  10,NSATEM) = 1

!*          7.2.3 REAL PART


!*          7.2.3.1 RADIANCE BIAS CORRECTION

      NCMTORB  = 2

!*          7.2.3.2 1D VAR RADIANCE COST

      NCM1DVC  = 3

!*          7.2.3.3 RADIANCE DEPARTURE

      NCMTORDE = 4

!*          7.3   SATEM (LEVEL-1C RADIANCE)
!                 AT THE MOMENT THERE ARE 4 ENTRIES:
!                 1. DATUM EVENTS (PART 2)
!                 2. RADIANCE BIAS CORRECTION
!                 3. 1D VAR RADIANCE COST
!                 4. RADIANCE DEPARTURE


!*          7.3.1 BODY LEN.

      NCMTBLN (   8,NSATEM) = 4
      NCMTBLNI(   8,NSATEM) = 1

!*          7.3.2 INTEGER PART


!*          7.3.2.1 DATUM EVENTS (PART 2) WORD POSITION 

      NCMDEV2(   8,NSATEM) = 1

!*          7.3.3 REAL PART


!*          7.3.3.1 RADIANCE BIAS CORRECTION

      NCMTORBA = 2

!*          7.3.3.2 1D VAR RADIANCE COST

      NCM1DVCA = 3

!*          7.3.3.3 RADIANCE DEPARTURE

      NCMTORDEA= 4

!*          7.4   SATEM (SSMI/TRMM)
!                 AT THE MOMENT THERE ARE 4 ENTRIES:
!                 1. DATUM EVENTS (PART 2)
!                 2. RADIANCE BIAS CORRECTION
!                 3. 1D VAR RADIANCE COST
!                 4. RADIANCE DEPARTURE
!                 5. CHANNEL CENTRE FREQUENCY
!                 6. CHANNEL BAND WIDTH
!                 7. ANTENNA POLARISATION


!*          7.4.1 BODY LEN.

      NCMTBLN (  11,NSATEM) = 7
      NCMTBLNI(  11,NSATEM) = 1

!*          7.4.2 INTEGER PART


!*          7.4.2.1 DATUM EVENTS (PART 2) WORD POSITION 

      NCMDEV2(  11,NSATEM) = 1

!*          7.4.3 REAL PART


!*          7.4.3.1 RADIANCE BIAS CORRECTION

      NCMSSRB  = 2

!*          7.4.3.2 1D VAR RADIANCE COST

      NCMS1DVC = 3

!*          7.4.3.3 RADIANCE DEPARTURE

      NCMSSRDE = 4

!*          7.4.3.4 CHANNEL CENTRE FREQUENCY

      NCMSSCCF = 5

!*          7.4.3.5 CHANNEL BAND WIDTH

      NCMSSCBW = 6

!*          7.4.3.6 ANTENNA POLARISATION

      NCMSSANP = 7
!*
!-----------------------------------------------------------------------

!        8.       PAOB
!                 ----
!                 AT THE MOMENT THERE IS ONLY 1 ENTRY:
!                 1. DATUM EVENTS (PART 2)


!*          8.0   BODY LEN.

      DO JSET = 1 , NPAOCT
        NCMTBLN (JSET,NPAOB ) = 1
        NCMTBLNI(JSET,NPAOB ) = 1
      ENDDO

!*          8.1   INTEGER PART


!*          8.1.1 DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NPAOCT
        NCMDEV2(JSET,NPAOB ) = 1
      ENDDO

!*          8.2   REAL PART

!*
!-----------------------------------------------------------------------

!        9.       SCATTEROMETER
!                 -------------
!                 AT THE MOMENT THERE ARE 4 ENTRIES:
!                 1. DATUM EVENTS (PART 2)
!                 2. BEAM AZIMUTH ANGLE
!                 3. BEAM INCIDENCE ANGLE
!                 4. Kp
!                 5. INVERSION RESIDUAL OF FIRST SOLUTION
!                 6. INVERSION RESIDUAL OF SECOND SOLUTION
!                 7. DIRECTIONAL SKILL


!*          8.0   BODY LEN.

      DO JSET = 1 , NSCACT
        NCMTBLN (JSET,NSCATT) = 7
        NCMTBLNI(JSET,NSCATT) = 1
      ENDDO

!*          9.1   INTEGER PART


!*          9.1.1 DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NSCACT
        NCMDEV2(JSET,NSCATT) = 1
      ENDDO

!*          9.2   REAL PART


!*          9.2.1 BEAM AZIMUTH ANGLE

      NCMSCBAA = 2

!*          9.2.2 BEAM INCIDENCE ANGLE

      NCMSCBIA = 3

!*          9.2.3 Kp (INSTRUMENT NOISE)

      NCMSCKP  = 4

!*          9.2.4 INVERSION RESIDUAL OF FIRST SOLUTION

      NCMSCIRF = 5

!*          9.2.5 INVERSION RESIDUAL OF SECOND SOLUTION

      NCMSCIRS = 6

!*          9.2.6 DIRECTIONAL SKILL

      NCMSCDIS = 7
!*
!-----------------------------------------------------------------------

!        10.      RAW RADIANCE
!                 ------------
!                 AT THE MOMENT THERE IS ONLY 1 ENTRY:
!                 1. DATUM EVENTS (PART 2)


!*          10.0  BODY LEN.

      DO JSET = 1 , NRARCT
        NCMTBLN (JSET,NRARAD) = 1
        NCMTBLNI(JSET,NRARAD) = 1
      ENDDO

!*          10.1  INTEGER PART


!*          10.1.1 DATUM EVENTS (PART 2) WORD POSITION 

      DO JSET = 1 , NRARCT
        NCMDEV2(JSET,NRARAD) = 1
      ENDDO

!*          10.2  REAL PART

!*
!-----------------------------------------------------------------------

!        11.      PACKED INFO. FORMAT
!                 -------------------

      CALL SUCMBDTP
!*
!-----------------------------------------------------------------------

!        12.      RETURN
!                 ------

      RETURN
      END SUBROUTINE SUCMABTD
