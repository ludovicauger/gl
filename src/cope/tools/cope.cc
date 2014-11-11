#include <vector>
#include <iostream>

#include "odbcapi.h"

#include "cope/core/TaskRunner.h"

using namespace std;
using namespace cope;

int main(int argc, char* argv[])
{
    if (argc < 2)
    {
        odb_start();
        cerr << "Usage: cope <task> <options>" << endl;
        return 1;
    }

    TaskRunner runner(argc, argv);
    runner.start();

    return 0;
}
