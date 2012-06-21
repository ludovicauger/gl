subroutine dpseuclid (n,x,y,sp)

#include "tsmbkind.h"
#include "hugekind.h"

use yom_distributed_vectors


IMPLICIT NONE
INTEGER_M :: n
REAL_H :: sp
type (distributed_vector)  :: x, y

sp = dot_product (x,y)

return
end
