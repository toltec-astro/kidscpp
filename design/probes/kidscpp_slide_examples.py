"""Compile the displayed C++ and run the displayed CLI/YAML examples.

Run with the Tolteca Python environment (NumPy and netCDF4).
Uses the existing native installation and its recorded dependency paths. Writes
only temporary products and ignored design/slides/.qa/ records.
"""
from pathlib import Path
import json
import os
import re
import subprocess
import tempfile
import sys

DESIGN = Path(__file__).resolve().parents[1]
REPO = DESIGN.parent
WORKSPACE = REPO.parent
QA = DESIGN / 'slides/.qa/kidscpp-native-reduction'
QA.mkdir(parents=True, exist_ok=True)
DECK = DESIGN / 'kidscpp-native-reduction.md'
KIDS = REPO / 'build-native/kidscpp'
DATA = WORKSPACE / 'tolteca_test_data/data_lmt/toltec/tcs/toltec0'
TUNE = DATA / 'toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc'
TIME = DATA / 'toltec0_131289_000_0002_2025_03_19_12_25_40.nc'
sys.path.insert(0, str(REPO / 'tests/conformance'))
from tune_acquisition import create_empty, append_rows

text = DECK.read_text()
sections = {m[1]: m[2] for m in re.finditer(r'^# ([^\n]+)\n(.*?)(?=^---\s*$|\Z)', text, re.M | re.S)}

def snippet(title, language):
    return re.search(r'```'+language+r'\n(.*?)\n```', sections[title], re.S)[1]

def run(args, **kwargs):
    result = subprocess.run(args, capture_output=True, text=True, **kwargs)
    if result.returncode:
        print(result.stdout)
        print(result.stderr)
        result.check_returncode()
    return result.stdout

cpp = QA / 'cpp-examples'
cpp.mkdir(exist_ok=True)
(cpp/'main.cpp').write_text('''#include <kids/io/toltec.h>
#include <kids/reduce/workflow.h>
#include <array>
#include <cassert>
#include <iostream>
namespace ki = kids::io;
namespace kr = kids::reduce;
namespace kw = kids::reduce;
int main(int argc, char** argv) {
    assert(argc == 4);
    const std::filesystem::path tune_path = argv[1];
    const std::filesystem::path timestream_path = argv[2];
    {
'''+snippet('Native sweep reduction API','cpp')+'''
    assert(index.block_table.size() == std::stoi(argv[3]));
    assert(sweep.i.rows() == 177 && sweep.i.cols() == 633);
    assert(fitted.model_params.channels.size() == 633);
    assert(fitted.model_params.parameters.cols() == fitted.model_params.model.parameters.size());
    }
    {
'''+snippet('Timestream solving API','cpp')+'''
    assert(divisor == 4.0);
    assert(solved.x.rows() == 256 && solved.x.cols() == 633);
    assert(solved.r.rows() == solved.x.rows());
    assert(solved.flags.cols() == solved.x.cols());
    }
    std::cout << "Both displayed C++ examples passed\\n";
}
''')
(cpp/'CMakeLists.txt').write_text('''cmake_minimum_required(VERSION 3.25)
project(kidscpp_slide_examples LANGUAGES CXX)
find_package(kidscpp CONFIG REQUIRED COMPONENTS workflow)
add_executable(slide_examples main.cpp)
target_link_libraries(slide_examples PRIVATE kids::workflow)
''')
cache = (REPO/'build-native/installed_fitting/CMakeCache.txt').read_text()
args = ['cmake','-S',str(cpp),'-B',str(cpp/'build'),'-DCMAKE_BUILD_TYPE=Debug']
for key in ['CMAKE_PREFIX_PATH','CMAKE_CXX_COMPILER','kidscpp_DIR','tula_DIR']:
    value = re.search(r'^'+key+r':[^=]*=(.*)$',cache,re.M)
    if value: args.append('-D'+key+'='+value[1])
(QA/'cpp-configure.log').write_text(run(args))
(QA/'cpp-build.log').write_text(run(['cmake','--build',str(cpp/'build'),'-j4']))
cpp_result = run([str(cpp/'build/slide_examples'),str(TUNE),str(TIME),'2'])
with tempfile.TemporaryDirectory(prefix='kidscpp-first-sweep-slide-') as directory:
    first = Path(directory) / TUNE.name
    create_empty(TUNE, first)
    append_rows(TUNE, first, range(1770), populated_slots=1)
    first_result = run([str(cpp/'build/slide_examples'),str(first),str(TIME),'1'])
with tempfile.TemporaryDirectory(prefix='kidscpp-cli-slide-') as directory:
    d = Path(directory)
    (d/'tune.nc').symlink_to(TUNE)
    (d/'timestream.nc').symlink_to(TIME)
    (d/'solve.yaml').write_text(snippet('Standalone CLI and YAML configuration','yaml')+'\n')
    env = dict(os.environ, PATH=str(KIDS.parent)+os.pathsep+os.environ.get('PATH',''))
    cli = run(['sh','-eu','-c',snippet('Standalone CLI and YAML configuration','sh')],cwd=d,env=env)
    for name in ['tune.ecsv','probes.ecsv','solved.nc']:
        assert (d/name).is_file(), name
    (QA/'cli-examples.log').write_text(cli)
report = {'cpp': cpp_result.strip(), 'first_block_with_spare_header': first_result.strip(), 'cli': 'status, fit and YAML solve passed',
          'inputs': [str(TUNE), str(TIME)], 'configuration': {'calibration_accumlen':524288, 'data_accumlen':2097152, 'normalization':4}}
(QA/'example-results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
