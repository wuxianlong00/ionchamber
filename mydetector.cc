#include <TApplication.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TTree.h>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <iomanip>
#include <TGraph.h>          // 用于替换 ViewSignal 进行手动绘图
#include <TString.h>         // 用于构建 Filter 字符串
#include <ROOT/RDataFrame.hxx> // RDataFrame 核心
#include <ROOT/RVec.hxx>       // RDataFrame 使用的向量类型
#include <ROOT/TThreadExecutor.hxx>
#include <thread>            // 用于获取硬件线程数
#include <algorithm> // 用于字符串替换和处理
#include <cctype>    // 用于 std::tolower
#include <cstring>   // 用于 std::strlen
#include <memory>
#include <atomic>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/ComponentComsol.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/ViewDrift.hh"
#include "Garfield/ViewFEMesh.hh"
#include "Garfield/ViewField.hh"
#include "Garfield/ViewMedium.hh"
#include "Garfield/ViewSignal.hh"
//geant4是mm garfield是cm
using namespace Garfield;
using namespace ROOT;
// 辅助函数：清理字符串，使其适用于文件名
std::string CleanStringForFilename(const char* input_cstr) {
    if (!input_cstr) return "";
    std::string input = input_cstr;

    // 1. 将空格替换为下划线
    std::replace(input.begin(), input.end(), ' ', '_');

    // 2. 移除所有非字母、非数字、非下划线的字符。
    // 特殊处理：我们移除常见的单位 M, e, V, P, a, s, n, 等，保留数字和下划线
    input.erase(std::remove_if(input.begin(), input.end(),
                               [](char c) {
                                   // 保留字母、数字、下划线以外的字符
                                   return !std::isalnum(static_cast<unsigned char>(c)) && c != '_';
                               }), input.end());

    // 3. 将所有字符转为小写 (可选，为了更好的一致性)
    std::transform(input.begin(), input.end(), input.begin(),
                   [](unsigned char c){ return std::tolower(c); });

    // 4. 移除 Geant4 默认输出中的一些单位缩写（可选，但推荐清理）
    std::string cleaned = input;
    size_t pos;
    if ((pos = cleaned.find("mev")) != std::string::npos) cleaned.replace(pos, 3, "mev");
    if ((pos = cleaned.find("ns")) != std::string::npos) cleaned.replace(pos, 2, "ns");
    if ((pos = cleaned.find("pa")) != std::string::npos) cleaned.replace(pos, 2, "pa");

    return cleaned;
}


int main(int argc, char* argv[]) {
  //TApplication app("app", &argc, argv); 图形窗口管理器
//==================================================================
  // Load the field map.
  ComponentComsol fm;
  fm.Initialise("../EField/mesh.mphtxt", "../EField/dielectrics.dat", "../EField/field.txt", "cm");
  // 然后，加载你为阳极计算的权重势文件，并给它 "anode" 标签
  fm.SetWeightingPotential("../EField/wfield.txt", "anode");
    //fm.EnableMirrorPeriodicityX();
  //fm.EnableMirrorPeriodicityY();
  fm.PrintRange();
//==================================================================
  // Setup the gas.
  MediumMagboltz gas;
  // **  使用 LoadGasFile 导入您的自定义气体文件 **
  gas.LoadGasFile("../gas/G4_AIR/G4_AIR_10000pa.gas");

  // Set the Penning transfer efficiency.
  // constexpr double rPenning = 0.51;
  // constexpr double lambdaPenning = 0.;
  //gas.EnablePenningTransfer(rPenning, lambdaPenning, "ar");
  // Load the ion mobilities.
  //gas.LoadIonMobility("IonMobility_Ar+_Ar.txt");
    gas.LoadIonMobility("../gas/IonMobility_O2+_Air.txt");
  // Associate the gas with the corresponding field map material.
  fm.SetGas(&gas);
  fm.PrintMaterials();
//==================================================================
  /*std::cout << "\n--- 检查关键位置的 Status 码 ---\n";

  // 创建一个方便调用的函数 (Lambda) 来探测任意点的状态
  auto ProbeStatus = [&](double x, double y, double z) {
    double ex, ey, ez, v;
    Medium* m = nullptr;
        int status = 0;
        fm.ElectricField(x, y, z, ex, ey, ez, v, m, status);
        std::cout << "Status at (" << x << ", " << y << ", " << z << "): " << status;
        if (m) {
            std::cout << " | Medium: " << m->GetName() << std::endl;
        } else {
            std::cout << " | Medium: null" << std::endl;
        }
    };

    // 在这里调用 ProbeStatus 函数来检查您关心的点
    // 请将下面的 z 坐标修改为您中间电极的确切位置
    double z_middle_plate = 4.3022; // 假设这是您中间极板的z坐标
    ProbeStatus(0., 0., z_middle_plate + 0.01); // 检查极板前
    ProbeStatus(0., 0., z_middle_plate);         // 检查极板上
    ProbeStatus(0., 0., z_middle_plate - 0.01); // 检查极板后

    std::cout << "------------------------------------------\n";

    // 在这里暂停程序，等待用户确认
    std::cout << "\nStatus 检查完成。按回车键继续执行可视化和模拟..." << std::endl;
    std::cin.get(); // 程序会在这里暂停，直到您按下回车*/
//==================================================================
  // 使用气体盒子的实际边界来定义传感器和视图的范围
    std::atomic<ULong64_t> processed{0};//全局原子计数器
  constexpr double X_GAS_MAX = 2.0;
  constexpr double Y_GAS_MAX = 2.0;
  constexpr double Z_MIN_GAS = 2.3022; // 4.3022 - 2.0
  constexpr double Z_MAX_GAS = 6.3022; // 4.3022 + 2.0
  // 定义可视化的安全区域，通常比气体范围略小
  constexpr double X_VIEW_SIZE_CM = 1.9;
// Z 轴视图范围：使用气体盒子的边界
  constexpr double Z_MIN_COOR_CM = Z_MIN_GAS;
  constexpr double Z_MAX_COOR_CM = Z_MAX_GAS;

// 替换为你实际施加的电压范围 (单位 V)
// 你的实际电压范围是 [-350.0 V, 0.0 V]
  constexpr double V_APPLIED_MIN = -350.0;
  constexpr double V_APPLIED_MAX = 0.0;
//==================================================================
  std::cout << "\n--- 验证点 C: 绘制电势等值线图 ---\n";
  ViewField fieldView(&fm);
  constexpr bool plotField = true;
  if (plotField) {
    // Set the normal vector of the viewing plane (xz plane).
    // 下面的设置是观察 x-z 平面 (法向量沿 y 轴)，且该平面穿过 y=0 的位置。
    // 1. 创建画布
    TCanvas* cf = new TCanvas("cf", "ElectricPotential", 600, 600);
    cf->SetLeftMargin(0.16);
    // 2. 将画布与 ViewField 关联
    fieldView.SetCanvas(cf);

    // 3. 对 VewField 进行所有绘图设置
    //    告诉它要看哪个平面 (x-z 平面)
    fieldView.SetPlane(0, -1, 0, 0, 0, 0);
    fieldView.SetArea(-X_VIEW_SIZE_CM, Z_MIN_COOR_CM, X_VIEW_SIZE_CM, Z_MAX_COOR_CM);
    fieldView.SetVoltageRange(V_APPLIED_MIN, V_APPLIED_MAX);

    fieldView.PlotContour();
      cf->SaveAs("../current/ElectricPotential.png");

      // 2. 释放画布cf所占用的内存
      delete cf;
  }
//==================================================================


    std::cout << "\n--- 验证点 D: 绘制气体输运特性图 ---\n";
    /*ViewMedium view(&gas);
    // 注意：这里没有调用 SetMagneticField，因此默认磁场为 0

    TCanvas cV("cV", "Electron Velocity", 600, 600);
    view.SetCanvas(&cV);
    view.PlotElectronVelocity();

    TCanvas cD("cD", "Electron Diffusion", 600, 600);
    view.SetCanvas(&cD);
    view.PlotElectronDiffusion();

    TCanvas cT("cT", "Townsend Coefficient", 600, 600);
    view.SetCanvas(&cT);
    view.PlotElectronTownsend();

    TCanvas cA("cA", "Attachment Coefficient", 600, 600);
    view.SetCanvas(&cA);
    view.PlotElectronAttachment();*/

    //TCanvas cI("cI", "Ion Velocity", 600, 600);
    //view.SetCanvas(&cI);
    //view.PlotIonVelocity();
//==================================================================
//==================================================================
  const double z_right_surface = 5.0191;
  const double z_middle_upper_surface = 4.3023;
  const double z_middle_lower_surface = 4.3021;
  const double z_left_surface = 3.5853;

// 中间板的中心是区分两个区域的界线
  const double z_middle_center = 4.3022;

// 安全距离，用于在代码中避开有问题的边界
  const double safety_margin = 0.001; // 10 um
// Create the sensor.
  Sensor sensor(&fm);
// Sensor 区域必须和你的气体域（即场图范围）保持一致 **
// 关键步骤：告诉 Sensor 要为名为 "anode" 的电极计算信号
  sensor.AddElectrode(&fm, "anode");

  sensor.SetTimeWindow(0., 1., 25000);

// =================================================================
// =================================================================
  std::cout << "\n--- 正在從 ROOT 檔案讀取運行資訊和能量沉積點 ---\n";
  TFile* inputFile = TFile::Open("../deposition/B1_depositions.root", "READ");
  if (!inputFile || inputFile->IsZombie()) {
      std::cerr << "錯誤: 無法打開 B1_depositions.root!\n";
      return 1;
  }

// 步驟 1：讀取 runInfo TTree 中的元數據
  TTree* runTree = (TTree*)inputFile->Get("runInfo");

  // 準備 C++ 變數來接收元數據
  char particleName[100] = "Unknown", energy[100] = "N/A", gasName[100] = "N/A", pressure[100] = "N/A";
  char nEventsStr[100] = "0", timeWindowStr[100] = "N/A";
  long long totalEvents = 0; // 用於累加 Geant4 的總事件數
  long long nRunEntries = 0;
  if (runTree) {
    runTree->SetBranchAddress("ParticleName", particleName);
    runTree->SetBranchAddress("Energy", energy);
    runTree->SetBranchAddress("Gas", gasName);
    runTree->SetBranchAddress("Pressure", pressure);
    runTree->SetBranchAddress("NEvents", nEventsStr);
    runTree->SetBranchAddress("TimeWindow", timeWindowStr);
// 遍歷 runInfo 中的每一行來累加事件總數
    nRunEntries = runTree->GetEntries();
    for (long long i = 0; i < nRunEntries; ++i) {
      runTree->GetEntry(i);
      try {
        totalEvents += std::stoll(nEventsStr);
      } catch (const std::invalid_argument& e) {
        std::cerr << "警告: 無法將 NEvents '" << nEventsStr << "' 轉換為數字。\n";
      }
    }

// 為了顯示和命名，我們只需要第一行的元數據
    if (nRunEntries > 0) {runTree->GetEntry(0);}
      std::cout << "--- 運行元數據讀取成功 ---\n";
      std::cout << "  粒子: " << particleName << "\n";
      std::cout << "  能量: " << energy << "\n";
      std::cout << "  Geant4 初始事件總數: " << totalEvents << " (來自 " << nRunEntries << " 個執行緒)\n";
      std::cout << "  氣體: " << gasName << ", 氣壓: " << pressure << "\n";
      std::cout << "  Geant4 時間窗口: " << timeWindowStr << "\n";
    } else {
        std::cerr << "警告: 未找到 'runInfo' TTree，無法獲取運行資訊。\n";
    }
//==================================================================

// 检查是否成功读取了至少一个 runInfo 条目
if (nRunEntries == 0) {
        std::cerr << "致命错误: 未从 runInfo TTree 中获取任何元数据，无法构建文件名。\n";
        // 可以在这里设置一个默认文件名或直接退出
        // return 1;
    }

    // 1. 使用辅助函数清理元数据字符串
    std::string pName = CleanStringForFilename(particleName);
    std::string energyStr = CleanStringForFilename(energy);
    std::string gasStr = CleanStringForFilename(gasName);
    std::string pressureStr = CleanStringForFilename(pressure);
    std::string timeWinStr = CleanStringForFilename(timeWindowStr);
    std::string eventsStr = CleanStringForFilename(std::to_string(totalEvents).c_str());

    // 2. 使用 stringstream 构建动态文件名
    std::stringstream nameStream;
    nameStream << pName << "_"
               << energyStr << "_"
               << gasStr << "_"
               << pressureStr << "_"
               << timeWinStr << "_"
               << eventsStr << "evts" // 将事件数加入命名
               << "_signal";

    // 3. 将最终文件名存储在一个 const 字符串变量中，供后续使用
    const std::string baseFileName = nameStream.str();

    std::cout << "\n--- 动态生成的文件名: " << baseFileName << " ---\n";
//==================================================================// 创建雪崩模拟器
  //AvalancheMC avalanche(&sensor);
// (可选) 开启漂移轨迹可视化
//  ViewDrift driftView;
  //avalanche.EnablePlotting(&driftView);//// 将模拟器与查看器关联起来// 这一步【必须】在开始模拟电子漂移之前完成
// 在固定点循环释放大量电子
// -----------------------------------------------------------------
    // 步驟 2：讀取 depositions TTree 並進行漂移模擬
    // -----------------------------------------------------------------
    /*TTree* depTree = (TTree*)inputFile->Get("depositions");
    if (!depTree) {
        std::cerr << "錯誤: 在檔案中找不到 'depositions' TTree!\n";
        inputFile->Close();
        return 1;
    }

    // 準備 C++ 變數來接收能量沉積數據
    double x_mm = 0., y_mm = 0., z_mm = 0., t_ns = 0., edep_eV = 0.;
    depTree->SetBranchAddress("x_mm", &x_mm);
    depTree->SetBranchAddress("y_mm", &y_mm);
    depTree->SetBranchAddress("z_mm", &z_mm);
    depTree->SetBranchAddress("t_ns", &t_ns);
    depTree->SetBranchAddress("edep_eV", &edep_eV);*/


    //ROOT::EnableImplicitMT();
    const unsigned int nSlots = ROOT::GetThreadPoolSize();//自动获取计算机有多少个可用的 CPU 核心
    std::cout << "--- 启用 RDataFrame 多线程，使用 " << nSlots << " 个线程 ---\n";
    // 從氣體物件中動態獲取 W 值
    const double w_gas = gas.GetW();
    if (w_gas <= 0) {
        std::cerr << "錯誤: 氣體的 W 值無效，請檢查氣體檔案。\n";
        return 1;
    }
    std::cout << "使用氣體的 W 值: " << w_gas << " eV\n";

    // 步驟 3：为 nSlots 个线程创建独立的 Sensor 和 AvalancheMC 实例
    std::cout << "--- 正在为每个线程创建独立的 Sensor 和 AvalancheMC 实例 ---\n";

    // ★ 修改：存储智能指针 (std::unique_ptr)
    std::vector<std::unique_ptr<Sensor>> sensor_vector;
    std::vector<std::unique_ptr<AvalancheMC>> avalanche_vector;

    sensor_vector.reserve(nSlots);
    avalanche_vector.reserve(nSlots);

    const double t_window_start = 0.;
    const double t_window_step = 1.;//bin 1 ns
    const unsigned int t_window_bins = 25000;

    for (unsigned int i = 0; i < nSlots; ++i) {
        // 1. 创建 Sensor
        // ★ 修改：使用 std::make_unique 在堆上创建对象，并用 push_back 添加指针
        sensor_vector.push_back(std::make_unique<Sensor>(&fm));

        // ★ 修改：使用 -> 箭头操作符来访问指针指向的对象的成员
        sensor_vector[i]->AddElectrode(&fm, "anode");
        sensor_vector[i]->SetTimeWindow(t_window_start, t_window_step, t_window_bins);

        // 2. 创建 AvalancheMC，并将其与对应的 Sensor 关联
        // ★ 修改：使用 .get() 获取原始指针传给 AvalancheMC 的构造函数
        avalanche_vector.push_back(std::make_unique<AvalancheMC>(sensor_vector[i].get()));
    }
    std::cout << "--- 已创建 " << nSlots << " 套线程本地的 Sensor/AvalancheMC ---\n";


    // 步驟 4：构建 RDataFrame 和 Filter
    // Filter 逻辑完全复制自您的 TTree 循环，用于提前过滤掉无效沉积点
    // 注意：TTree 中是 'z_mm' (mm), 您的 C++ 变量 (g_z) 是 cm
    // Filter 必须在正确的单位上进行比较 (z_mm / 10. 转换为 cm)
    std::string z_filter = TString::Format(
            // 区域 1: 上层间隔 (z_middle_upper_surface < g_z < z_right_surface)
            "( (z_mm / 10. > %f) && (z_mm / 10. < %f) ) || "
            // 区域 2: 下层间隔 (z_left_surface < g_z < z_middle_lower_surface)
            "( (z_mm / 10. > %f) && (z_mm / 10. < %f) )",
            z_middle_upper_surface,
            z_right_surface,
            z_left_surface,
            z_middle_lower_surface
    ).Data();

    std::cout << "--- [RDataFrame] 正在构建 Filter: " << z_filter << "\n";


    // 打开您的 ROOT 文件
    RDataFrame df("depositions", "../deposition/B1_depositions.root");
    // 只需要传递字符串表达式即可
    auto valid_df = df.Range(100).Filter(z_filter);// 告诉 RDataFrame 该 Filter

    // 步驟 5：使用 Take() 将所有过滤后的数据一次性读入内存
    std::cout << "--- [RDataFrame] 正在将过滤后的数据读入内存 (Take)... ---\n";
    // .Value() 触发 RDataFrame 的事件循环
    auto x_mm_vec = ROOT::RVec<double>(*valid_df.Take<double>("x_mm"));
    auto y_mm_vec = ROOT::RVec<double>(*valid_df.Take<double>("y_mm"));
    auto z_mm_vec = ROOT::RVec<double>(*valid_df.Take<double>("z_mm"));
    auto t_ns_vec = ROOT::RVec<double>(*valid_df.Take<double>("t_ns"));
    auto edep_vec = ROOT::RVec<double>(*valid_df.Take<double>("edep_eV"));


    const auto nEntries = x_mm_vec.size();//rdataframe准备了一切计划 直到我们第一次要掉出来size的时候它才真的去过滤 那时候它已经知道要准备哪些了
    std::cout << "--- [RDataFrame] 数据读取完毕。总计 " << nEntries << " 个有效沉积点 ---\n";
    // 開始事件循環

    // 步驟 6：定义并行工作函数 (Lambda)
    auto slotWork = [&](unsigned int slot, ULong64_t begin, ULong64_t end)
    {
        // 获取此线程专属的 Sensor 和 AvalancheMC
        Sensor&  localSensor  = *sensor_vector[slot];
        AvalancheMC& localAv  = *avalanche_vector[slot];
        auto thread_start = std::chrono::steady_clock::now();
        // 遍历分配给该线程的数据块 [begin, end)
        for (auto i = begin; i < end; ++i) {
            ULong64_t cnt = processed.fetch_add(1) + 1;
            if (cnt % 1000 == 0 || cnt == nEntries) {
                double percent = 100.0 * cnt / nEntries;
                std::cout << "[Thread " << slot << "] [Progress] " << cnt << " / " << nEntries
                          << " (" << std::fixed << std::setprecision(2) << percent << "%)"
                          << std::endl;
            }
            // --- 这里的逻辑与您原先的 TTree 循环内部完全一致 ---

            // 坐標单位转换 (从 mm 转换为 cm)
            const double g_x = x_mm_vec[i] / 10.;
            const double g_y = y_mm_vec[i] / 10.;
            const double g_z = z_mm_vec[i] / 10.;
            const double t   = t_ns_vec[i];

            // 计算產生的电子-离子对数量
            const int nPairs = static_cast<int>(round(edep_vec[i] / w_gas));

            if (nPairs <= 0) continue;

            // ★★★ 关键逻辑：根据初始Z坐标判断并设置Area ★★★
            // (Filter 已经保证 g_z 在这两个区域之一)
            if (g_z > z_middle_upper_surface && g_z < z_right_surface) {
                // 粒子起始于上层间隔
                localSensor.SetArea(-X_GAS_MAX, -Y_GAS_MAX, z_middle_upper_surface + safety_margin,
                                    X_GAS_MAX, Y_GAS_MAX, z_right_surface);

            } else { // 自动为 (g_z > z_left_surface && g_z < z_middle_lower_surface)
                // 粒子起始于下层间隔
                localSensor.SetArea(-X_GAS_MAX, -Y_GAS_MAX, z_left_surface,
                                    X_GAS_MAX, Y_GAS_MAX, z_middle_lower_surface - safety_margin);
            }

            // 内层循环：漂移电子和离子
            for (int j = 0; j < nPairs; ++j) {
                localAv.DriftElectron(g_x, g_y, g_z, t);
                localAv.DriftIon(g_x, g_y, g_z, t);
            }
            // --- 逻辑结束 ---
        }
        auto thread_end = std::chrono::steady_clock::now();
        std::chrono::duration<double> thread_elapsed = thread_end - thread_start;

        // ===== 打印这个线程的统计 =====
        std::cout << "[Thread " << slot << "] 处理 "
                  << (end - begin) << " 事件，耗时 "
                  << thread_elapsed.count() << " 秒，速率 "
                  << (end - begin) / thread_elapsed.count() << " 事件/秒\n";
    }; // Lambda 定义结束

// 步驟 7：启动线程池，并行执行 slotWork
    std::cout << "--- [TThreadExecutor] 开始并行计算 " << nEntries << " 个沉积点... ---\n";
    ROOT::TThreadExecutor pool(nSlots);//pool 管理器会注册 这 8 个线程，把它们纳入自己的管理之下

// --- 【開始手動任務分塊】 ---

// 1. 計算每個線程（任務）應該處理多少資料
//    (確保 chunkSize 至少為 1，避免 nEntries < nSlots 時出錯)
    ULong64_t chunkSize = (nEntries + nSlots - 1) / nSlots;
    if (chunkSize == 0 && nEntries > 0) chunkSize = 1;

// 2. 創建一個「任務範圍」的向量 (std::vector)
//    這將是我們傳遞給 Foreach 的 `args`
    std::vector<std::pair<ULong64_t, ULong64_t>> tasks;
    for (unsigned int i = 0; i < nSlots; ++i) {
        ULong64_t begin = i * chunkSize;
        ULong64_t end = (i + 1) * chunkSize;

        if (begin >= nEntries) break; // 任務是空的，停止創建
        if (end > nEntries) end = nEntries; // 確保最後一個任務不會超出範圍

        tasks.push_back({begin, end});
    }

// 3. 定義一個「任務執行器」Lambda (F func)
    auto taskIndices = ROOT::TSeq<unsigned int>(0, tasks.size()); // ★★★ 使用 'tasks.size()' ★★★
    auto taskRunner = [&](unsigned int i) {

        // 'i' 現在就是我們需要的「slot」編號！
        const unsigned int slot = i;

        // 從 'tasks' 向量中取出這個 slot 對應的任務範圍
        const ULong64_t begin = tasks[i].first;  // ★★★ 從 'tasks' 讀取 ★★★
        const ULong64_t end   = tasks[i].second; // ★★★ 從 'tasks' 讀取 ★★★

        // 呼叫您 *現有* 的 slotWork 函數
        slotWork(slot, begin, end);
    };
// 4. 【正確的執行方式】
//    這呼叫了 TThreadExecutor.hxx 中定義的:
//    pool.Foreach(F func, std::vector<T> &args, ...)
//    其中 F = taskRunner, T = std::pair<ULong64_t, ULong64_t>
    std::cout << "--- [TThreadExecutor] 正在提交 " << tasks.size() << " 個大型任務到線程池... ---\n";
    pool.Foreach(taskRunner, taskIndices);

// --- 【任務分塊結束】 ---

    std::cout << "--- [TThreadExecutor] 所有 " << nSlots << " 个线程计算完成 ---\n";


    // 步驟 8：合并（Reduction）所有线程的信号
    std::cout << "--- 正在合并 " << nSlots << " 个线程的信号 ---\n";

    // 创建一个“主”信号向量，用于累加
    std::vector<double> master_signal_fC_per_ns(t_window_bins, 0.0);

    // 遍历每个线程的 Sensor，将其信号累加到主向量中
    for (auto& local_sensor_ptr : sensor_vector) {
        for (unsigned int i = 0; i < t_window_bins; ++i) {
            master_signal_fC_per_ns[i] += local_sensor_ptr->GetSignal("anode", i);
        }
    }
    std::cout << "--- 信号合并完毕 ---\n";

    // 步骤 9：关闭 ROOT 文件（RDataFrame 已读取完毕）
    // 注意：`inputFile` 是您原始代码中的变量名，这里我们不再需要它
    // RDataFrame df(...) 会自动处理文件的打开和关闭。
    // inputFile->Close(); // 这一行现在可以删除了，或者如果您在 RDataFrame 之前打开了它，现在关闭
    // 确保 inputFile->Close() 在 RDataFrame 之后
    inputFile->Close(); // 保留您原始的关闭语句



//==================================================================
//  std::cout << "\n--- 正在绘制piaoyiquxian ---\n";
 // TCanvas* cDrift = new TCanvas("cDrift", "Drift Lines");
  //driftView.SetCanvas(cDrift);//electron:orange ion:red
  //driftView.Plot(true);
  //driftView.Plot3d();
// =================================================================
// ★★★ 开始执行注入 ★★★
// =================================================================
    std::cout << "\n--- 正在准备时间向量以便注入 'sensor' ---\n";

// 步骤 1：创建时间向量 (ts)
// (使用您在步骤 5 定义的常量)
    std::vector<double> time_ns_vec;
    time_ns_vec.reserve(t_window_bins);
    for (unsigned int i = 0; i < t_window_bins; ++i) {
        time_ns_vec.push_back(t_window_start + i * t_window_step);
    }

// 步骤 2：调用 SetSignal 将合并后的信号 (is) 和时间 (ts) 注入 'sensor'
    std::cout << "--- 正在将合并后的信号注入到 'sensor' 对象... ---\n";
    sensor.SetSignal("anode", time_ns_vec, master_signal_fC_per_ns);
//

// =================================================================

// =================================================================
// 【新代码】：将合并后的主信号 (master_signal) 写入 TXT 文件
// =================================================================
    const std::string dataFileName = "../current/" + baseFileName + ".txt";

    std::cout << "\n--- 动态生成的 TXT 文件路径: " << dataFileName << " ---\n";


    // 1. 准备单位转换系数
    constexpr double ns_to_s = 1.0E-9;
    constexpr double fC_per_ns_to_A = 1.0E-6;

    // 2. 创建并打开 TXT 文件
    std::ofstream dataFile(dataFileName);

    if (!dataFile.is_open()) {
        std::cerr << "错误: 无法创建纯数据文件: " << dataFileName << std::endl;
        return 1; // 假设在 main 函数中
    }

    // 3. 检查您的向量大小是否匹配
    if (time_ns_vec.size() != master_signal_fC_per_ns.size()) {
        std::cerr << "警告: 时间和信号向量大小不匹配! 可能导致数据错误。\n";
    }

    // 4. 写入数据列 (纯数据)：
    //    循环遍历您本地的向量，而不是从 sensor 读取
    for (size_t i = 0; i < time_ns_vec.size(); ++i) {

        // 单位转换
        const double time_s = time_ns_vec[i] * ns_to_s;
        const double current_A = master_signal_fC_per_ns[i] * fC_per_ns_to_A;

        // 写入文件
        dataFile << std::scientific << std::setprecision(8) << time_s // Time in s
                 << "\t"
                 << std::scientific << std::setprecision(8) << current_A // Current in A
                 << "\n";
    }

    // 5. 关闭文件
    dataFile.close();
    std::cout << "--- 纯数据已成功写入文件: " << dataFileName << " ---\n";
// =================================================================

// =================================================================
  std::cout << "\n--- 正在绘制感应电流信号图 ---\n";
    const std::string imageFileName = "../current/" + baseFileName + ".png";
// 2. 创建一个专门用于信号可视化的 ViewSignal 对象
  ViewSignal signalView;
// 3. 将存储着数据的 sensor 对象设置给 signalView
  signalView.SetSensor(&sensor);
// 4. 创建一个新的 ROOT 画布 (Canvas) 用于显示信号
  TCanvas* cSignal = new TCanvas("cSignal", "Induced Current Signal on Anode");
// 5. 将画布设置给 signalView，告诉它在哪里绘图
  signalView.SetCanvas(cSignal);
// 6. 命令 signalView 从 sensor 中取出名为 "anode" 的信号并绘制出来
  signalView.PlotSignal("anode");
    cSignal->SaveAs(imageFileName.c_str());

    // 2. 释放画布 cSignal 占用的内存
    delete cSignal;

    std::cout << "--- 信号图已成功写入文件: " << imageFileName << " ---\n";
// =================================================================
// 启动 ROOT 应用，显示所有画布
  //app.Run(true);图形窗口管理器

}
