/// @file PreprocessingTask.h
/// @author Tomas Kral, ECMWF, 2012

#include "cope/core/PreprocessingTask.h"

#include <vector>
#include <iostream>

#include "cope/core/TaskFactory.h"
#include "cope/core/ReportReader.h"
#include "cope/core/ReportWriter.h"
#include "cope/core/ReportFilter.h"
#include "cope/core/ReportFilterFactory.h"
#include "cope/core/FilterChain.h"
#include "cope/utils/Settings.h"

using namespace std;

namespace {

template <typename ReaderIterator, typename WriterIterator, typename Functor>
WriterIterator process(ReaderIterator input, ReaderIterator end, WriterIterator output, Functor& functor)
{
    output->columns() = input->columns();
    output->writeHeader();

    while (input != end)
    {
        *output = functor(*input);
        ++input;
        ++output;
    }

    return output;
}

void usage(ostream& stream)
{
    stream << "Usage: cope preprocessing <obstream|settings> <input.odb> <output.odb>" << endl;
}

std::string extension(const std::string& filename)
{
    if (filename.find_last_of(".") != std::string::npos)
        return filename.substr(filename.find_last_of(".") + 1);
    else
        return "";
}

} // namespace (anonymous)

namespace cope {

namespace { TaskFactoryMaker<PreprocessingTask> factory("preprocessing"); }

PreprocessingTask::PreprocessingTask(int argc, char* argv[])
  : Task(argc, argv)
{}

void PreprocessingTask::run()
{
    if (argc() < 4)
    {
        Log::error() << "cope: Error: Wrong number of arguments." << endl;
        usage(Log::error());
        return;
    }

    const string obsStream(argv(1));
    const string inputFile(argv(2));
    const string outputFile(argv(3));

    ReportReader reader(inputFile);
    ReportWriter writer(outputFile);

    if (extension(obsStream) == "json")
    {
#if defined(__xlC__)
        ASSERT(!"JSON config files not supported on this platform");
#else
        Settings settings;
        loadSettings(obsStream, settings);
        Settings filterSettings(settings.get_child("filters"));
        FilterChain filterChain;

        for (Settings::const_iterator it = filterSettings.begin();
                it != filterSettings.end(); ++it)
        {
            std::string filterName(it->first);
            Log::info() << "Initializing filter: " << filterName << endl;
            ReportFilter* filter = ReportFilterFactory::create(filterName, reader.begin()->columns());
            ASSERT(filter != 0);
            const Settings& settings = it->second;
            filter->loadSettings(settings);
            filterChain.append(filter);
        }

        process(reader.begin(), reader.end(), writer.begin(), filterChain);

        return;
#endif
    }

    ReportFilter* filter = ReportFilterFactory::create(obsStream, reader.begin()->columns());
    ASSERT(filter != 0);
    process(reader.begin(), reader.end(), writer.begin(), *filter);
}

} // namespace cope
