subroutine dpseuclid (n,x,y,sp)

#include "tsmbkind.h"
#include "hugekind.h"

use CONTROL_VECTORS

IMPLICIT NONE
INTEGER_M :: n
REAL_H :: sp
type(control_vector)  :: x, y

sp = dot_product (x,y)

return
end
