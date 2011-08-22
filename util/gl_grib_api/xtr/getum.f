#ifdef NOTYETFIXED
      SUBROUTINE GETUM(nx,ny,key,pmsl,ps,
     x                 t2m,r2m,u10m,v10m,accprl,accprc,
     x                 ntotal,lunarc)
C

      USE glkind, ONLY: jpim,jprb
      USE typez
      USE GRIBLIST

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER(KIND=jpim) ntyp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NX,NY
      REAL(KIND=jprb) ps(NX*NY),        pmsl(nx*ny),
     x     t2m(nx*ny),        r2m(nx*ny),
     x    u10m(nx*ny),       v10m(nx*ny),
     x  accprl(nx*ny),     accprc(nx*ny),
     x  ntotal(nx*ny)

      INTEGER(KIND=jpim) LUNARC

      TYPE(grib_api_key)  :: key

C
C-----------------------------------------------------------------------
C
C    0.3  LOCAL DECLARATIONS
C
      INTEGER(KIND=jpim) IERR
C
C-----------------------------------------------------------------------
C
C*    4.0   OPEN THE FIELD DATA BASE FILE
C

C
C-----------------------------------------------------------------------
C
C*     5.0   READ SURFACE DATA
C
C
C*             5.2  READ PS
C
      key%levtype = 103
      key%shortname = 001
      key%level = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PMSL)

C
C*             5.2  READ PS
C
      key%levtype = 'surface'
      key%shortname = 001
      key%level = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PS)
C
C
C
C*             5.4  2 metre temperature
C
      key%levtype = 'surface'
      key%shortname = 011
      key%level = 002
      CALL GREAD(LUNARC,NX,NY,KEY,T2M)
C
C
C*             5.5  2 metre relative humidity
C
      key%levtype = 'surface'
      key%shortname = 052
      key%level = 002
      CALL GREAD(LUNARC,NX,NY,KEY,R2M)

C
C*             5.6  10 metre u wind component
C
      key%levtype = 'surface'
      key%shortname = 033
      key%level = 010
      CALL GREAD(LUNARC,NX,NY,KEY,U10M)
C
C
C*             5.7  10 metre v wind component
C
      key%levtype = 'surface'
      key%shortname = 034
      key%level = 010
      CALL GREAD(LUNARC,NX,NY,KEY,V10M)
C
C
C*             5.8  Total precipitation
C
      key%levtype = 'surface'
      key%shortname = 061
      key%level = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)
      ACCPRC = 0._jprb
C
C
C     Total cloud cover

      key%levtype = 'surface'
      key%shortname = 071
      key%level = 000
      CALL GREAD(LUNARC,NX,NY,KEY,NTOTAL)

C
C
C-----------------------------------------------------------------------
C
C*      6.0 CLOSE THE FIELD DATA BASE FILE
C
      CALL PBCLOSE(LUNARC,IERR)
C
C-----------------------------------------------------------------------
C
C

      RETURN
      END
#endif
