      MODULE COMKEY

      IMPLICIT NONE

!*     COMKEY - BUFR KEY

!          D. VASILJEVIC   ECMWF    27/9/93


!      NAME            TYPE             MEANING
!      ----            ----             -------
!      NKY001           I   LEN. OF SECTION 2 IN BYTES
!      NKYTYP           I   RDB TYPE
!      NKYSBT           I   RDB SUBTYPE
!      NKYYEA           I   YEAR
!      NKYMON           I   MONTH
!      NKYDAY           I   DAY
!      NKYHOU           I   HOUR
!      NKYMIN           I   MINUTE
!      NKYSEC           I   SECONDE
!      NKYLNW           I   LONGITUDE 1
!      NKYLTS           I   LATITUDE 1
!      NKYLNE           I   LONGITUDE 2
!      NKYLTN           I   LATITUDE 2
!      NKYNUM           I   NO. OF SUBSETS
!      NKYSID           I   ID (NUMERIC AS SATELLITE NO.)
!      NKY016           I   ID (CCITTA5) ONE CHARACTER
!      NKY017           I   ID (CCITTA5) ONE CHARACTER
!      NKY018           I   ID (CCITTA5) ONE CHARACTER
!      NKY019           I   ID (CCITTA5) ONE CHARACTER
!      NKY020           I   ID (CCITTA5) ONE CHARACTER
!      NKY021           I   ID (CCITTA5) ONE CHARACTER
!      NKY022           I   ID (CCITTA5) ONE CHARACTER
!      NKY023           I   ID (CCITTA5) ONE CHARACTER
!      NKY024           I   ID (CCITTA5) ONE CHARACTER
!      NKY025           I   TOTAL BUFR MESSAGE LEN. IN BYTES
!      NKY026           I   DAY (RDB INSERTION)
!      NKY027           I   HOUR (RDB INSERTION)
!      NKY028           I   MINUTE (RDB INSERTION)
!      NKY029           I   SECONDE (RDB INSERTION)
!      NKY030           I   DAY (MDB INSERTION)
!      NKY031           I   HOUR (MDB INSERTION)
!      NKY032           I   MINUTE (MDB INSERTION)
!      NKY033           I   SECONDE (MDB INSERTION)
!      NKY034           I   CORRECTION NO.
!      NKY035           I   PART RECEIVED (FOR TEMP/PILOT)
!      NKY036           I   NOT USED
!      NKY037           I   CORRECTION NO.
!      NKY038           I   PART RECEIVED (FOR TEMP/PILOT)
!      NKY039           I   NOT USED
!      NKY040           I   CORRECTION NO.
!      NKY041           I   PART RECEIVED (FOR TEMP/PILOT)
!      NKY042           I   NOT USED
!      NKY043           I   CORRECTION NO. 
!      NKY044           I   PART RECEIVED (FOR TEMP/PILOT) 
!      NKY045           I   NOT USED
!      NKY046           I   LOWEST QC % CONFIDENCE

      INTEGER NKY001 
      INTEGER NKYTYP 
      INTEGER NKYSBT 
      INTEGER NKYYEA 
      INTEGER NKYMON 
      INTEGER NKYDAY 
      INTEGER NKYHOU 
      INTEGER NKYMIN 
      INTEGER NKYSEC 
      INTEGER NKYLNW 
      INTEGER NKYLTS 
      INTEGER NKYLNE 
      INTEGER NKYLTN 
      INTEGER NKYNUM 
      INTEGER NKYSID 
      INTEGER NKY016 
      INTEGER NKY017 
      INTEGER NKY018 
      INTEGER NKY019 
      INTEGER NKY020 
      INTEGER NKY021 
      INTEGER NKY022 
      INTEGER NKY023 
      INTEGER NKY024 
      INTEGER NKY025 
      INTEGER NKY026 
      INTEGER NKY027 
      INTEGER NKY028 
      INTEGER NKY029 
      INTEGER NKY030 
      INTEGER NKY031 
      INTEGER NKY032 
      INTEGER NKY033 
      INTEGER NKY034 
      INTEGER NKY035 
      INTEGER NKY036 
      INTEGER NKY037 
      INTEGER NKY038 
      INTEGER NKY039 
      INTEGER NKY040 
      INTEGER NKY041 
      INTEGER NKY042 
      INTEGER NKY043 
      INTEGER NKY044 
      INTEGER NKY045 
      INTEGER NKY046 

!-----------------------------------------------------------------------

      END MODULE COMKEY
