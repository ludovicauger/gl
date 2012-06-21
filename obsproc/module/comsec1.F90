MODULE COMSEC1


#include "tsmbkind.h"

IMPLICIT NONE


!*     COMSEC1 - BUFR SECTION 1

!          D. VASILJEVIC   ECMWF    27/9/93


!      NAME            TYPE             MEANING
!      ----            ----             -------
!      NS1001           I   LEN. OF SEC. 1 IN BYTES
!      NS1002           I   BUFR EDITON NO.
!      NS1003           I   ORIGINATING CENTRE
!      NS1004           I   UPDATE SQ. NO.
!      NS1005           I   FLAG (PRESENCE OF SECTION 2 IN MESSAGE)
!      NS1006           I   BUFR MESSAGE TYPE (BUFR TABLE A)
!      NS1007           I   BUFR MESSAGE SUBTYPE (LOCAL USE)
!      NS1008           I   VERSION NO. OF LOCAL TABLE USED
!      NS100C           I   CENTURY YEAR
!      NS1010           I   MONTH
!      NS1011           I   DAY
!      NS1012           I   HOUR
!      NS1013           I   MINUTE
!      NS1014           I   BUFR MESSAGE TABLE NO.
!      NS1015           I   VERSION NO. OF MASTER TABLE USED
!      NS1016           I   LOCAL ADP CENTRE INFORMATION (BYTE BY BYTE)
!      NS1017           I
!      NS1018           I
!      NS1019           I
!      NS1020           I
!      NS1021           I
!      NS1022           I
!      NS1023           I
!      NS1024           I
!      NS1025           I
!      NS1026           I
!      NS1027           I
!      NS1028           I
!      NS1029           I
!      NS1030           I
!      NS1031           I
!      NS1032           I
!      NS1033           I
!      NS1034           I
!      NS1035           I
!      NS1036           I
!      NS1037           I
!      NS1038           I
!      NS1039           I
!      NS1040           I

INTEGER_M :: NS1001
INTEGER_M :: NS1002
INTEGER_M :: NS1003
INTEGER_M :: NS1004
INTEGER_M :: NS1005
INTEGER_M :: NS1006
INTEGER_M :: NS1007
INTEGER_M :: NS1008
INTEGER_M :: NS1009
INTEGER_M :: NS1010
INTEGER_M :: NS1011
INTEGER_M :: NS1012
INTEGER_M :: NS1013
INTEGER_M :: NS1014
INTEGER_M :: NS1015
INTEGER_M :: NS1016
INTEGER_M :: NS1017
INTEGER_M :: NS1018
INTEGER_M :: NS1019
INTEGER_M :: NS1020
INTEGER_M :: NS1021
INTEGER_M :: NS1022
INTEGER_M :: NS1023
INTEGER_M :: NS1024
INTEGER_M :: NS1025
INTEGER_M :: NS1026
INTEGER_M :: NS1027
INTEGER_M :: NS1028
INTEGER_M :: NS1029
INTEGER_M :: NS1030
INTEGER_M :: NS1031
INTEGER_M :: NS1032
INTEGER_M :: NS1033
INTEGER_M :: NS1034
INTEGER_M :: NS1035
INTEGER_M :: NS1036
INTEGER_M :: NS1037
INTEGER_M :: NS1038
INTEGER_M :: NS1039
INTEGER_M :: NS1040

!-----------------------------------------------------------------------

END MODULE COMSEC1
