cmake_minimum_required(VERSION 3.12)
project(mydetector_debug)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(ROOT_DIR "/home/age/ROOT/root/cmake")

# ① 去掉 RDataFrame
find_package(ROOT REQUIRED
        COMPONENTS
        Core
        Gui
        Hist
        Tree
        TreePlayer
        Thread
        ROOTVecOps
        )
set(Garfield_DIR /home/age/garfield++/garfieldpp/install/lib/cmake/Garfield)
find_package(Garfield REQUIRED)

if(TARGET Garfield::Garfield)
    message(STATUS "Garfield++ found successfully.")
else()
    message(FATAL_ERROR "find_package(Garfield++) failed to create the Garfield::Garfield target.")
endif()
add_executable(mydetector mydetector.cc)

# ② 把头文件路径带上（conda 下有时需要）
target_include_directories(mydetector PRIVATE ${ROOT_INCLUDE_DIRS})

# ③ 链接库列表里保留 ROOT::RDataFrame 没问题
target_link_libraries(mydetector
        PUBLIC
        Garfield::Garfield
        ROOT::Core
        ROOT::Gui
        ROOT::Hist
        ROOT::Tree
        ROOT::TreePlayer
        ROOT::ROOTVecOps
        ROOT::Thread
        )
if(TARGET ROOT::RDataFrame)
    target_link_libraries(mydetector PRIVATE ROOT::RDataFrame)
    message(STATUS "✅ ROOT::RDataFrame target found and linked.")
else()
    find_library(ROOT_RDataFrame_LIB
            NAMES ROOTDataFrame        # 库名
            HINTS ${ROOT_LIBRARY_DIR}  # ROOT 库目录
            REQUIRED)                  # 找不到就停
    target_link_libraries(mydetector PRIVATE ${ROOT_RDataFrame_LIB})
    message(STATUS "✅ Manually linked libROOTDataFrame.so: ${ROOT_RDataFrame_LIB}")
endif()
