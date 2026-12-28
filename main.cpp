#include <iostream>
#include <sstream>
#include <fstream>
#include <vector>
#include <map>
#include <algorithm>
#include <optional>
#include <exception>
#include <cmath>
#include <numeric>

#include <TVirtualFitter.h>
#include <TLatex.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TF1.h>

#include <TH2.h>
#include <TLine.h>
#include <TMarker.h>
#include <TStyle.h>
#include <TPaveText.h>

#include <bits/stdc++.h>

#include <regex>

#include "structs.h"

#include "data.h"

#include "calculationsaw.h"

#include "utils.h"

class my_error: public std::exception
{
public:
    my_error(const std::string& message) : _message{message}
    {}
    const char* what() const noexcept override
    {
        return _message.c_str();
    }
private:
    std::string _message;
};


std::map<std::string, Data> getData(const std::string &fileName,
                          const std::map<int, std::string> &columnElement,
                          const std::map<std::string, ChemResult> &chem,
                          const std::regex &pattern);

class FitFunction1
{
public:
    FitFunction1(const std::vector<Point> &points, const size_t s)
        : points_{points}, s_{s} {}

    double operator() (double *x, double *par)
    {
        double arg{x[0]};
        int idx{ std::min(static_cast<int>(std::round(arg)), static_cast<int>(points_.size() - 1)) };
        auto val{0.0};
        if (idx < static_cast<int>(s_)) {
            val = ( par[3]
                  - par[4] * par[0] * getElementResultValue_("O", points_.at(idx)).value_or(0.0)
                  - par[2] * par[4]
                  - par[5] * getElementResultValue_("C", points_.at(idx)).value_or(0.0)
                  - par[6] * getElementResultValue_("N", points_.at(idx)).value_or(0.0) )
                  / ( 1.0 - par[1] * par[4] );
        } else {
            val = ( par[0] * getElementResultValue_("O", points_.at(idx)).value_or(0.0)
                   - par[1] * points_.at(idx - s_).chemResult.a.value()
                   + par[2] );
        }
        return val;
   }

private:
    std::optional<double> getElementResultValue_(const std::string &element, const Point &point) {
        for (const auto& e : point.fitResult.elementResults) {
            if (e.name == element) {
                return e.value;
            }
        }
        return std::nullopt;
    }
    const std::vector<Point> points_;
    const size_t s_;
};



struct Points {
    std::vector<std::string> l;
    std::vector<double> x;
    std::vector<double> xErr;
    std::vector<double> y;
    std::vector<double> yErr;
    std::vector<double> d;
};

void writePointsToFile(const std::string fileName, const Points &points);

void findExcludedPoints(const std::vector<Point> &points);
void process(const std::vector<Point> &points, const ChemResult::Type &value);
double getPredicatedValueByType(const FitResult &fr, const ChemResult::Type &type, TF1 *f);
std::vector<Point> getPredicatedPointsByType(const std::map<std::string, Data> &data, const ChemResult::Type &type, TF1 *f);



double calculateStdAbsCon(const std::vector<Point> &points) {
    if (points.empty()) {
        return 0.0;
    }
    double sumSquaredDiff = 0.0;
    for (size_t i = 0; i < points.size(); ++i) {
        const double diff = points.at(i).y - points.at(i).x;
        sumSquaredDiff += diff * diff;
    }
    return std::sqrt(sumSquaredDiff / points.size());
}

double calculateStdAbsCon(const Points& points) {
    if (points.x.empty()) return 0.0;

    double sumSquaredDiff = 0.0;
    for (size_t i = 0; i < points.x.size(); ++i) {
        const double diff = points.y[i] - points.x[i];
        sumSquaredDiff += diff * diff;
    }
    return std::sqrt(sumSquaredDiff / points.x.size());
}

double calculateAvg(const std::vector<double>& values) {
    if (values.empty()) return 0.0;
    return std::accumulate(values.begin(), values.end(), 0.0) / values.size();
}

double calculateCorr(const std::vector<Point>& points) {
    const size_t n{points.size()};
    if (n < 2) {
        throw std::invalid_argument("Need at least 2 points to calculate correlation");
    }

    double sumX{0.0};
    double sumY{0.0};
    for (const auto& p : points) {
        sumX += p.x;
        sumY += p.y;
    }
    const double meanX = sumX / n;
    const double meanY = sumY / n;

    double cov{0.0};
    double varX{0.0};
    double varY{0.0};
    for (const auto& p : points) {
        const double dx = p.x - meanX;
        const double dy = p.y - meanY;
        cov  += dx * dy;
        varX += dx * dx;
        varY += dy * dy;
    }

    const double denom{std::sqrt(varX * varY)};
    if (denom == 0.0) {
        throw std::runtime_error("Cannot compute correlation: zero variance");
    }
    return cov / denom;
}

std::pair<double, double> calculateAvgXY(const std::vector<Point>& points) {
    if (points.empty()) return {0.0, 0.0};
    auto avgX{0.0};
    auto avgY{0.0};
    for (const auto &item : points) {
        avgX += item.x;
        avgY += item.y;
    }
    avgX /= points.size();
    avgY /= points.size();
    return {avgX, avgY};
}

double calculateStdAbsRep(const std::vector<Point>& points) {
    if (points.empty()) return 0.0;
    auto avg = 0.0;
    for (const auto &item : points) {
        avg += item.x;
    }
    avg /= points.size();

    double sumSquaredDiff = 0.0;

    for (const auto &item : points) {
        const double diff = item.x - avg;
        sumSquaredDiff += diff * diff;
    }
    return std::sqrt(sumSquaredDiff / points.size());
}

double calculateStdAbsRep(const std::vector<double>& values) {
    if (values.empty()) return 0.0;

    double sumSquaredDiff = 0.0;
    auto avg = calculateAvg(values);
    for (size_t i = 0; i < values.size() - 1; ++i) {
        const double diff = values[i + 1] - avg;
        sumSquaredDiff += diff * diff;
    }
    return std::sqrt(sumSquaredDiff / values.size());
}

/**
* @brief Извлекает точки данных (Point) из мапы с данными по указанному типу химического результата.
*
* Функция перебирает все записи в data, для каждой записи обходит все fitResults,
* и для каждого fitResult проверяет наличие значения указанного типа (A или W).
* Если значение найдено, создаётся Point с соответствующими данными.
*
* @param data Ссылка на константную мапу, где ключ - идентификатор образца (std::string),
* значение - структура Data, содержащая fitResults и chemResult.
* @param type Тип химического результата (ChemResult::Type), определяющий,
* какое поле использовать: A (зольность) или W (влажность).
*
* @return std::vector<Point> Вектор объектов Point, каждый из которых содержит:
* - sample: идентификатор образца (ключ из data)
* - chemResult: полная структура химического результата
* - x: порядковый номер точки в векторе (начиная с 0)
* - xErr: всегда 0.0 (погрешность по оси X отсутствует)
* - y: значение выбранного параметра (A или W)
* - yErr: погрешность по оси Y (рассчитывается как err * value)
* - fitResult: соответствующий результат фитирования
*
* @note Погрешность по Y вычисляется по формуле: yErr = err * value,
* где err - константа для данного типа (0.1 для A, 0.03 для W).
* @note Порядковый номер точки (x) определяется как текущий размер вектора,
* поэтому нумерация начинается с 0 и идёт по порядку добавления.
* @warning Если значение для указанного типа отсутствует (std::nullopt),
* точка не создаётся и пропускается.
* @see Data, Point, ChemResult::Type
*/
std::vector<Point> getPointsByType(const std::map<std::string, Data> &data, const ChemResult::Type &type) {
    std::vector<Point> points;
    for (const auto &[key, value] : data) {
        for (const auto &fr : value.fitResults) {
            std::optional<double> v;
            double err{0.0};
            switch (type) {
            case (ChemResult::Type::A):
                v = value.chemResult.a;
                err = 0.1;
                break;
            case (ChemResult::Type::W):
                v = value.chemResult.w;
                err = 0.03;
                break;
            }
            if (v.has_value()) {
                Point point;
                point.sample = key;
                point.chemResult = value.chemResult;
                point.x = points.size();
                point.xErr = 0.0;
                point.y = v.value();
                point.yErr = err * v.value();
                point.fitResult = fr;
                points.push_back(point);
            }
        }
    }
    return points;
};


void findExcludedPoints(const std::vector<Point> &points, const double limit = 1.0) {
    struct ExcludedPoint : Point {
        double d;
    };

    std::vector<ExcludedPoint> excludedPoints{};
    for (size_t i{0}; i < points.size(); ++i) {
        excludedPoints.push_back(ExcludedPoint{points.at(i), std::abs(points.at(i).x - points.at(i).y)});
    }
    excludedPoints.erase(std::remove_if(excludedPoints.begin(), excludedPoints.end(),
                                 [&limit](const ExcludedPoint& a) { return a.d <= limit; }), excludedPoints.end());
    std::cout << "It is proposed to exclude..." << std::endl;
    for (const auto &item : excludedPoints) {
        std::cout << item.sample << " " << std::endl;
    }
    std::cout << std::endl;
}

void process(const std::vector<Point> &points, const ChemResult::Type &value) {
    std::vector<Point> points_p;
    const std::string valueStr{value == ChemResult::Type::A ? "A" : "W"};
    points_p.insert(points_p.end(), points.cbegin(), points.cend());
    std::unique_ptr<TGraphErrors> gr_p{new TGraphErrors(points_p.size())};
    for (size_t i{0}; i < points_p.size(); i++) {
        gr_p.get()->SetPoint(i, points_p.at(i).x, points_p.at(i).y);
        // gr_p.get()->SetPointError(i, points_p.at(i).xErr, points_p.at(i).yErr);
    }

    {
        std::ofstream ofs{"results.csv"};
        if (ofs.is_open()) {
            for (const auto &points_p_Item : points_p) {
                ofs << points_p_Item.sample
                    << " "
                    << points_p_Item.subCategory
                    << " "
                    << points_p_Item.x
                    << " "
                    << points_p_Item.y
                    << std::endl;
            }
            ofs.close();
        }
    }

    gr_p.get()->SetMarkerSize(1.0);
    gr_p.get()->SetMarkerStyle(21);

    auto itMin = std::max_element(points_p.begin(), points_p.end(),
                                  [](const Point& a, const Point& b) {
                                return a.y > b.y;
                                  });
    auto itMax = std::max_element(points_p.begin(), points_p.end(),
                               [](const Point& a, const Point& b) {
                                return a.y < b.y;
                               });
    auto min{(*itMin).y * 0.25};
    auto max{(*itMax).y * 1.75};

    std::unique_ptr<TH2D> h2d_p{new TH2D("h2d_p", "h2d_p", 100, min, max, 100, min, max)};
    h2d_p.get()->SetStats(0);

    auto doubleToString = [](double value, int precision = 2) {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(precision) << value;
        return oss.str();
    };

    std::ostringstream ss;
    ss.str("");ss.clear();
    // ss << "stdAbs=" << doubleToString(calculateStdAbsCon(points_p)) << ";" + valueStr + "_{m}', %;" + valueStr + "_{c}, %";
    ss << ";" + valueStr + "_{m}', %;" + valueStr + "_{c}, %";
    h2d_p.get()->SetTitle(ss.str().c_str());

    const std::string psName_p{"output_p_" + valueStr + "_grad" + ".pdf"};
    std::unique_ptr<TCanvas> c_p{new TCanvas("c_p", "c_p", 1024, 960)};
    gPad->SetGrid();
    c_p.get()->Print((psName_p + '[').c_str());
    h2d_p.get()->Draw();
    std::unique_ptr<TLine> dLine{new TLine(min, min, max, max)};
    dLine.get()->Draw("SAME");
    gr_p.get()->Draw("P");

    std::vector<double> xAvg_p;
    for (const auto &item : points_p) {
        xAvg_p.push_back(item.x);
    }

    std::cout << "Avgs: " << calculateAvg(xAvg_p) << " " << "Number: " << xAvg_p.size() << std::endl;

//    findExcludedPoints(points_p, 1.0);

    std::map<std::pair<std::string, Color_t>, std::vector<Point>> subRanks{
        { std::make_pair(R"(ГБФ)", kBlue), {} }, // ГБФ
        { std::make_pair(R"(СКВП)", kOrange), {} }, // СКВП
        { std::make_pair(R"(ТИМАКС)", kGreen), {} }, // ТИМАКС
        { std::make_pair(R"(ТСГЦ)", kRed), {} }, // ТСГЦ
    };

    for (size_t i{0}; i < points_p.size(); ++i) {
        auto it = data_sample_rank.find(points_p.at(i).sample);
        if (it != data_sample_rank.end()) {
            for (auto &item : subRanks) {
                std::regex pattern(item.first.first);
                if (std::regex_search(it->second, pattern)) {
                    TMarker m{points_p.at(i).x, points_p.at(i).y, 21};
                    m.SetMarkerSize(1.5);
                    m.SetMarkerColor(item.first.second);
//                    m.DrawClone("SAME");
                    item.second.push_back(points_p.at(i));
                }
            }
        }
    }



    auto saveRanksToFile = [&](){
        const auto fileName{"ranks.txt"};
        std::ofstream ofs(fileName, std::ios::out);
        if (ofs.is_open()) {
            for (const auto &[key, value] : subRanks) {
                ofs << key.first << " ";
                for (const auto &item : value) {
                    ofs << item.sample << " ";
                }
                ofs << std::endl;
            }
            ofs.close();
        }
    };

//    saveRanksToFile();


//    for (const auto &[key, value] : subRanks) {
//        std::cout << key.first << " " << value.size() << std::endl;
//    }




    std::map<std::pair<std::string, Color_t>, std::vector<Point>> subPoints{
        { std::make_pair(R"(^\s*sample(?:1|2|172|173|174|175|184|185|186|187|224|264|267|329|331|334|336|338|339|455|469|471|472|473|476|478)\.\s*$)", kGreen), {} },
        { std::make_pair(R"(^\s*sample(?:37|38|39|40|63|64|65|66|77|78|79|80|81|82|109|116|117|118|119|232|237|238|239|252|253|254|255|287|290|293|327|382|386|389|391|392|414|415|416|417|419|423|500|501|502|503|505|508|510|512|514|515|536|537_\d+|539|542|551|565|566)\.\s*$)", kRed) , {} }
//        { std::make_pair(R"(sample(175|176_1|17[7-9]|18[0-7]|22[4-9]|23[0-2]|230_1|23[7-9]|24[0-3]|25[2-5]|264|267)\.)", kGreen), {} }, // grad
//        { std::make_pair(R"(sample(27[4-9]|28[0-3]|287|290|293|29[6-9]|30[0-5]|308|311|313|31[5-6]|318|32[1-3]|32[5-9]|33[0-1]|334|336|33[8-9]|34[1-4]|34[8-9]|35[0-4]|357|363|36[5-6]|369|371|38[1-9]|39[0-5]|39[8-9]|40[0-1])\.)", kRed), {} },
    };

     auto sampleToLabel = [](const std::string &sample){
         auto pos{sample.find_first_of(".")};
         auto label{sample};
         if (pos != std::string::npos) {
             label.erase(pos, 1);
         }
         const std::string subStr{"sample"};
         pos = label.find(subStr);
         if (pos != std::string::npos) {
             label = label.erase(pos, subStr.length());
         }
         return label;
     };

     for (size_t i{0}; i < points_p.size(); ++i) {
//         auto it = data_sample_rank.find(points_p.at(i).sample);
//         if (it != data_sample_rank.end()) {
//             std::cout << it->second << std::endl;
//         }
         for (auto &item : subPoints) {
             std::regex pattern(item.first.first);
             if (std::regex_search(points_p.at(i).sample, pattern)) {

                 TLatex l(points_p.at(i).x, points_p.at(i).y + 1.25 * points_p.at(i).xErr, sampleToLabel(points_p.at(i).sample).c_str());
                 l.SetTextAngle(90);
                 l.SetTextAlign(12);
                 l.SetTextSize(0.02);
//                 l.DrawClone("SAME");
                 TMarker m{points_p.at(i).x, points_p.at(i).y, 21};
                 m.SetMarkerSize(1.25);
                 m.SetMarkerColor(item.first.second);
                 m.DrawClone("SAME");
                 item.second.push_back(points_p.at(i));
             }
         }
     }

    struct SubCategory {
        std::string title;
        std::vector<uint> flags;
        Color_t color;
        std::vector<Point> points;
        double offset;
    };
    std::vector<SubCategory> subCategories
    {
//        { "1", {1}, kBlack, {}, 0 },
//        { "3", {3}, kBlack, {}, 0 },
        { "*", {4, 41, 42, 43, 44, 45, 46, 47, 48, 49, 410}, kBlack, {}, 0 },
        { "4, 45, 48, 410", {4, 45, 48, 410}, kGray, {}, 0 },
//        { "6", {6}, kBlack, {}, 0 },
        { "41", {41}, kRed, {}, 0 },
        { "42", {42}, kOrange, {}, 0 },
        { "43", {43}, kBlue, {}, 0 },
        { "44", {44}, kGreen, {}, 0 },
        { "45", {45}, kBlue, {}, 0 },
        { "46", {46}, kCyan, {}, 0 },
        { "47", {47}, kMagenta, {}, 0 },
        { "48", {48}, kGray, {}, 0 },
        { "49", {49}, kBrownCyan, {}, 0 },
//        { "51", {51}, kBlack, {}, 0 },
//        { "52", {52}, kBlack, {}, 0 },
//        { "53", {53}, kBlack, {}, 0 },
//        { "54", {54}, kBlack, {}, 0 },
        { "410", {410}, kRed, {}, 0 },
    };

    for (size_t i{0}; i < subCategories.size(); i++) {
        for (size_t j{0}; j < points_p.size(); ++j) {
            if (std::find(subCategories.at(i).flags.begin(), subCategories.at(i).flags.end(), points_p.at(j).subCategory) != subCategories.at(i).flags.end()) {
                Point p_ = points_p.at(j);
//                p_.x = p_.x + subCategories.at(i).offset;
                subCategories.at(i).points.emplace_back(p_);
//                subCategories.at(i).points.emplace_back(points_p.at(j));
            }
        }
    }

    for (const auto &subCategoriesItem : subCategories) {
        std::cout << subCategoriesItem.title << " " << subCategoriesItem.points.size() << std::endl;

        for (const auto &pointsItem : subCategoriesItem.points) {
            TLatex l(pointsItem.x, pointsItem.y + 1.25 * pointsItem.xErr, sampleToLabel(pointsItem.sample).c_str());
            l.SetTextAngle(90);
            l.SetTextAlign(12);
            l.SetTextSize(0.02);
    //        l.DrawClone("SAME");
            TMarker m{pointsItem.x, pointsItem.y, 21};
            m.SetMarkerSize(1.5);
            m.SetMarkerColor(subCategoriesItem.color);
            m.DrawClone("SAME");
        }
    }

    struct StatisticsValue {
        std::string title;
        std::string value;
    };

    struct Statistics {
        std::string title;
        Color_t color;
        std::vector<StatisticsValue> values;
    };

    std::vector<Statistics> statistics;
    for (const auto &subCategoriesItem : subCategories) {
        if (subCategoriesItem.points.size() < 3) {
            continue;
        }
        Statistics s;
        s.title = subCategoriesItem.title;
        s.color = subCategoriesItem.color;
        s.values.push_back({"#", subCategoriesItem.title});
        s.values.push_back({"n", doubleToString(subCategoriesItem.points.size(), 0)});
        auto avgXY{calculateAvgXY(subCategoriesItem.points)};
        s.values.push_back({"avgX", doubleToString(avgXY.first, 5)});
        s.values.push_back({"avgY", doubleToString(avgXY.second, 5)});
        s.values.push_back({"avgY-avgX", doubleToString(avgXY.second - avgXY.first, 5)});
        s.values.push_back({"stdAbs", doubleToString(calculateStdAbsCon(subCategoriesItem.points), 5)});
        s.values.push_back({"r", doubleToString(calculateCorr(subCategoriesItem.points), 5)});

        statistics.emplace_back(s);
    }

    std::ofstream ofs{"statistics.csv"};
    if (ofs.is_open()) {
        for (const auto &statisticsValuesItem : statistics.front().values) {
            ofs << statisticsValuesItem.title.c_str() << " ";
        }
        ofs << std::endl;
        for (const auto& statisticsItem : statistics) {
            for (const auto &statisticsValuesItem : statisticsItem.values) {
                ofs << statisticsValuesItem.value.c_str() << " ";
            }
            ofs << std::endl;
        }
        ofs.close();
    }

    if (!statistics.empty()) {
        double yRow = 0.85;
        double xCol = 0.15;
        double colWidth = 0.1;
        for (const auto &statisticsValuesItem : statistics.front().values) {
            TLatex *t = new TLatex(xCol, yRow, statisticsValuesItem.title.c_str());
            t->SetTextAlign(22);   // 2 = center horizontally, 2 = center vertically
            t->SetTextSize(0.02);
            t->SetNDC();
            t->Draw();
            xCol += colWidth;
        }
        yRow -= 0.025;
        for (const auto& statisticsItem : statistics) {
            double xCol = 0.15;
            for (const auto &statisticsValuesItem : statisticsItem.values) {
                TLatex *t = new TLatex(xCol, yRow, statisticsValuesItem.value.c_str());
                t->SetTextColor(statisticsItem.color);
                t->SetTextAlign(22);   // 2 = center horizontally, 2 = center vertically
                t->SetTextSize(0.02);
                t->SetNDC();
                t->Draw();
                xCol += colWidth;
            }
            yRow -= 0.025;
        }
    }



    c_p.get()->Print(psName_p.c_str());
    c_p.get()->Print((psName_p + ']').c_str());
    c_p.get()->Close();

    {
        const std::string psName_p{"output_measurement.pdf"};
        std::unique_ptr<TCanvas> c_p{new TCanvas("c_p", "c_p", 1024, 960)};
        gPad->SetGrid();
        c_p.get()->Print((psName_p + '[').c_str());
        for (const auto &subCategoriesItem : subCategories) {
            if (subCategoriesItem.points.size() < 3) {
                continue;
            }
            std::cout << subCategoriesItem.title << " " << subCategoriesItem.points.size() << std::endl;
            auto itMin = std::max_element(subCategoriesItem.points.begin(), subCategoriesItem.points.end(),
                                      [](const Point& a, const Point& b) {
                                    return a.y > b.y;
                                      });
            auto itMax = std::max_element(subCategoriesItem.points.begin(), subCategoriesItem.points.end(),
                                   [](const Point& a, const Point& b) {
                                    return a.y < b.y;
                                   });
            auto min{(*itMin).y * 0.5};
            auto max{(*itMax).y * 1.5};
            auto xMin = 0;
            auto xMax = subCategoriesItem.points.size() + 1;

            std::unique_ptr<TH2D> h2d_p{new TH2D("h2d_p", "h2d_p", 100, xMin, xMax, 100, min, max)};
            h2d_p.get()->SetStats(0);

            std::ostringstream ss;
            ss.str("");ss.clear();
            ss << subCategoriesItem.title << ";Meas (number);A_{pre}/#color[2]{A_{chem}} (%)";
            h2d_p.get()->SetTitle(ss.str().c_str());
            h2d_p.get()->Draw();

//            std::unique_ptr<TLine> dLine{new TLine(min, min, max, max)};
//            dLine.get()->Draw("SAME");
//            gr_p.get()->Draw("P");

            TGraph gr;
            TGraph gr_;
            double xx{0.0};
            for (const auto &pointsItem : subCategoriesItem.points) {
                ++xx;
                gr.SetPoint(xx - 1, xx, pointsItem.y);
                gr_.SetPoint(xx - 1, xx, pointsItem.x);
                gr.SetLineColor(kRed);
                gr_.SetLineColor(subCategoriesItem.color);
                gr.SetMarkerColor(kRed);
                gr_.SetMarkerColor(subCategoriesItem.color);
                gr.SetMarkerStyle(21);
                gr_.SetMarkerStyle(21);
                gr.SetMarkerSize(1.5);
                gr_.SetMarkerSize(1.5);
//                TLatex l(pointsItem.x, pointsItem.y + 1.25 * pointsItem.xErr, sampleToLabel(pointsItem.sample).c_str());
//                l.SetTextAngle(90);
//                l.SetTextAlign(12);
//                l.SetTextSize(0.02);
//            //        l.DrawClone("SAME");
//                TMarker m{xx, pointsItem.y, 21};
//                m.SetMarkerSize(1.5);
//                m.SetMarkerColor(subCategoriesItem.color);
//                m.DrawClone("SAME");
//                TMarker m_{xx, pointsItem.x, 21};
//                m_.SetMarkerSize(1.5);
//                m_.SetMarkerColor(kRed);
//                m_.DrawClone("SAME");
            }
            gr.Draw("PL SAME");
            gr_.Draw("PL SAME");
            h2d_p->GetXaxis()->SetRangeUser(xMin, xMax);
            h2d_p->GetYaxis()->SetRangeUser(min, max);
            c_p.get()->Print(psName_p.c_str());
        }

        c_p.get()->Print((psName_p + ']').c_str());
        c_p.get()->Close();
    }
}

double getPredicatedValueByType(const FitResult &fr, const ChemResult::Type &type, TF1 *f) {
    auto val_a{0.0};
    auto val_w{0.0};
    val_a = ( f->GetParameter(3)
             - f->GetParameter(4) * f->GetParameter(0) * fr.getElementResultByName("O").value
             - f->GetParameter(2) * f->GetParameter(4)
             - f->GetParameter(5) * fr.getElementResultByName("C").value
             - f->GetParameter(6) * fr.getElementResultByName("N").value
            )
            / ( 1.0 - f->GetParameter(1) * f->GetParameter(4) );
    val_w = ( f->GetParameter(0) * fr.getElementResultByName("O").value
             - f->GetParameter(1) * val_a
             + f->GetParameter(2) );

    auto val{0.0};
    switch (type) {
    case (ChemResult::Type::A):
        val = val_a;
        break;
    case (ChemResult::Type::W):
        val = val_w;
        break;
    }
    return val;
};

void process(const std::vector<Point> &points, const ChemResult::Type &value, const std::vector<Point> &points_random) {
    std::vector<Point> points_p;
    const std::string valueStr{value == ChemResult::Type::A ? "A" : "W"};
    points_p.insert(points_p.end(), points.cbegin(), points.cend());
    std::unique_ptr<TGraphErrors> gr_p{new TGraphErrors(points_p.size())};
    for (size_t i{0}; i < points_p.size(); i++) {
        gr_p.get()->SetPoint(i, points_p.at(i).x, points_p.at(i).y);
        // gr_p.get()->SetPointError(i, points_p.at(i).xErr, points_p.at(i).yErr);
    }

    {
        std::ofstream ofs{"results.csv"};
        if (ofs.is_open()) {
            for (const auto &points_p_Item : points_p) {
                ofs << points_p_Item.sample
                    << " "
                    << points_p_Item.subCategory
                    << " "
                    << points_p_Item.x
                    << " "
                    << points_p_Item.y
                    << std::endl;
            }
            ofs.close();
        }
    }

    return;

    gr_p.get()->SetMarkerSize(1.0);
    gr_p.get()->SetMarkerStyle(21);

    auto itMin = std::max_element(points_p.begin(), points_p.end(),
                                  [](const Point& a, const Point& b) {
                                return a.y > b.y;
                                  });
    auto itMax = std::max_element(points_p.begin(), points_p.end(),
                               [](const Point& a, const Point& b) {
                                return a.y < b.y;
                               });
    auto min{(*itMin).y * 0.25};
    auto max{(*itMax).y * 1.75};

    std::unique_ptr<TH2D> h2d_p{new TH2D("h2d_p", "h2d_p", 100, min, max, 100, min, max)};
    h2d_p.get()->SetStats(0);

    auto doubleToString = [](double value, int precision = 2) {
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(precision) << value;
        return oss.str();
    };

    std::ostringstream ss;
    ss.str("");ss.clear();
    // ss << "stdAbs=" << doubleToString(calculateStdAbsCon(points_p)) << ";" + valueStr + "_{m}', %;" + valueStr + "_{c}, %";
    ss << ";" + valueStr + "_{m}', %;" + valueStr + "_{c}, %";
    h2d_p.get()->SetTitle(ss.str().c_str());

    const std::string psName_p{"output_p_" + valueStr + ".pdf"};
    std::unique_ptr<TCanvas> c_p{new TCanvas("c_p", "c_p", 1024, 960)};
    gPad->SetGrid();
    c_p.get()->Print((psName_p + '[').c_str());
    h2d_p.get()->Draw();
    std::unique_ptr<TLine> dLine{new TLine(min, min, max, max)};
    dLine.get()->Draw("SAME");
    gr_p.get()->Draw("P");

    std::vector<double> xAvg_p;
    for (const auto &item : points_p) {
        xAvg_p.push_back(item.x);
    }

    std::cout << "Avgs: " << calculateAvg(xAvg_p) << " " << "Number: " << xAvg_p.size() << std::endl;

//    findExcludedPoints(points_p, 1.0);

    std::map<std::pair<std::string, Color_t>, std::vector<Point>> subRanks{
        { std::make_pair(R"(ГБФ)", kBlue), {} }, // ГБФ
        { std::make_pair(R"(СКВП)", kOrange), {} }, // СКВП
        { std::make_pair(R"(ТИМАКС)", kGreen), {} }, // ТИМАКС
        { std::make_pair(R"(ТСГЦ)", kRed), {} }, // ТСГЦ
    };

    for (size_t i{0}; i < points_p.size(); ++i) {
        auto it = data_sample_rank.find(points_p.at(i).sample);
        if (it != data_sample_rank.end()) {
            for (auto &item : subRanks) {
                std::regex pattern(item.first.first);
                if (std::regex_search(it->second, pattern)) {
                    TMarker m{points_p.at(i).x, points_p.at(i).y, 21};
                    m.SetMarkerSize(1.5);
                    m.SetMarkerColor(item.first.second);
//                    m.DrawClone("SAME");
                    item.second.push_back(points_p.at(i));
                }
            }
        }
    }



    auto saveRanksToFile = [&](){
        const auto fileName{"ranks.txt"};
        std::ofstream ofs(fileName, std::ios::out);
        if (ofs.is_open()) {
            for (const auto &[key, value] : subRanks) {
                ofs << key.first << " ";
                for (const auto &item : value) {
                    ofs << item.sample << " ";
                }
                ofs << std::endl;
            }
            ofs.close();
        }
    };

//    saveRanksToFile();


//    for (const auto &[key, value] : subRanks) {
//        std::cout << key.first << " " << value.size() << std::endl;
//    }




    std::map<std::pair<std::string, Color_t>, std::vector<Point>> subPoints{
//        { std::make_pair(R"(^\s*sample(?:1|2|172|173|174|175|184|185|186|187|224|264|267|329|331|334|336|338|339|455|469|471|472|473|476|478)\.\s*$)", kGreen), {} },
//        { std::make_pair(R"(^\s*sample(?:37|38|39|40|63|64|65|66|77|78|79|80|81|82|109|116|117|118|119|232|237|238|239|252|253|254|255|287|290|293|327|382|386|389|391|392|414|415|416|417|419|423|500|501|502|503|505|508|510|512|514|515|536|537_\d+|539|542|551|565|566)\.\s*$)", kRed) , {} }
//        { std::make_pair(R"(sample(175|176_1|17[7-9]|18[0-7]|22[4-9]|23[0-2]|230_1|23[7-9]|24[0-3]|25[2-5]|264|267)\.)", kGreen), {} }, // grad
//        { std::make_pair(R"(sample(27[4-9]|28[0-3]|287|290|293|29[6-9]|30[0-5]|308|311|313|31[5-6]|318|32[1-3]|32[5-9]|33[0-1]|334|336|33[8-9]|34[1-4]|34[8-9]|35[0-4]|357|363|36[5-6]|369|371|38[1-9]|39[0-5]|39[8-9]|40[0-1])\.)", kRed), {} },
    };

     auto sampleToLabel = [](const std::string &sample){
         auto pos{sample.find_first_of(".")};
         auto label{sample};
         if (pos != std::string::npos) {
             label.erase(pos, 1);
         }
         const std::string subStr{"sample"};
         pos = label.find(subStr);
         if (pos != std::string::npos) {
             label = label.erase(pos, subStr.length());
         }
         return label;
     };

     for (size_t i{0}; i < points_p.size(); ++i) {
//         auto it = data_sample_rank.find(points_p.at(i).sample);
//         if (it != data_sample_rank.end()) {
//             std::cout << it->second << std::endl;
//         }
         for (auto &item : subPoints) {
             std::regex pattern(item.first.first);
             if (std::regex_search(points_p.at(i).sample, pattern)) {

                 TLatex l(points_p.at(i).x, points_p.at(i).y + 1.25 * points_p.at(i).xErr, sampleToLabel(points_p.at(i).sample).c_str());
                 l.SetTextAngle(90);
                 l.SetTextAlign(12);
                 l.SetTextSize(0.02);
//                 l.DrawClone("SAME");
                 TMarker m{points_p.at(i).x, points_p.at(i).y, 21};
                 m.SetMarkerSize(1.25);
                 m.SetMarkerColor(item.first.second);
                 m.DrawClone("SAME");
                 item.second.push_back(points_p.at(i));
             }
         }
     }

    struct SubCategory {
        std::string title;
        std::vector<uint> flags;
        Color_t color;
        std::vector<Point> points;
        double offset;
    };
    std::vector<SubCategory> subCategories
    {
//        { "1", {1}, kBlack, {}, 0 },
//        { "3", {3}, kBlack, {}, 0 },
        { "*", {4, 41, 42, 43, 44, 45, 46, 47, 48, 49, 410}, kBlack, {}, 0 },
        { "4, 45, 48, 410", {4, 45, 48, 410}, kGray, {}, 0 },
//        { "6", {6}, kBlack, {}, 0 },
        { "41", {41}, kRed, {}, 0 },
        { "42", {42}, kOrange, {}, 0 },
        { "43", {43}, kBlue, {}, 0 },
        { "44", {44}, kGreen, {}, 0 },
        { "45", {45}, kBlue, {}, 0 },
        { "46", {46}, kCyan, {}, 0 },
        { "47", {47}, kMagenta, {}, 0 },
        { "48", {48}, kGray, {}, 0 },
        { "49", {49}, kBrownCyan, {}, 0 },
//        { "51", {51}, kBlack, {}, 0 },
//        { "52", {52}, kBlack, {}, 0 },
//        { "53", {53}, kBlack, {}, 0 },
//        { "54", {54}, kBlack, {}, 0 },
        { "410", {410}, kRed, {}, 0 },
    };

    for (size_t i{0}; i < subCategories.size(); i++) {
        for (size_t j{0}; j < points_p.size(); ++j) {
            if (std::find(subCategories.at(i).flags.begin(), subCategories.at(i).flags.end(), points_p.at(j).subCategory) != subCategories.at(i).flags.end()) {
                Point p_ = points_p.at(j);
//                p_.x = p_.x + subCategories.at(i).offset;
                subCategories.at(i).points.emplace_back(p_);
//                subCategories.at(i).points.emplace_back(points_p.at(j));
            }
        }
    }


    subCategories.push_back(
                { "random", {4, 41, 42, 43, 44, 45, 46, 47, 48, 49, 410}, kBlack, points_random, 0 }
                );

    for (const auto &subCategoriesItem : subCategories) {
        std::cout << subCategoriesItem.title << " " << subCategoriesItem.points.size() << std::endl;

        for (const auto &pointsItem : subCategoriesItem.points) {
            TLatex l(pointsItem.x, pointsItem.y + 1.25 * pointsItem.xErr, sampleToLabel(pointsItem.sample).c_str());
            l.SetTextAngle(90);
            l.SetTextAlign(12);
            l.SetTextSize(0.02);
    //        l.DrawClone("SAME");
            TMarker m{pointsItem.x, pointsItem.y, 21};
            m.SetMarkerSize(1.5);
            if (subCategoriesItem.title == "random") {
                m.SetMarkerSize(1.25);
                m.SetMarkerStyle(55);
            }
            m.SetMarkerColor(subCategoriesItem.color);
            m.DrawClone("SAME");
        }
    }

    struct StatisticsValue {
        std::string title;
        std::string value;
    };

    struct Statistics {
        std::string title;
        Color_t color;
        std::vector<StatisticsValue> values;
    };

    std::vector<Statistics> statistics;
    for (const auto &subCategoriesItem : subCategories) {
        if (subCategoriesItem.points.size() < 3) {
            continue;
        }
        Statistics s;
        s.title = subCategoriesItem.title;
        s.color = subCategoriesItem.color;
        s.values.push_back({"#", subCategoriesItem.title});
        s.values.push_back({"n", doubleToString(subCategoriesItem.points.size(), 0)});
        auto avgXY{calculateAvgXY(subCategoriesItem.points)};
        s.values.push_back({"avgX", doubleToString(avgXY.first, 5)});
        s.values.push_back({"avgY", doubleToString(avgXY.second, 5)});
        s.values.push_back({"avgY-avgX", doubleToString(avgXY.second - avgXY.first, 5)});
        s.values.push_back({"stdAbs", doubleToString(calculateStdAbsCon(subCategoriesItem.points), 5)});
        s.values.push_back({"r", doubleToString(calculateCorr(subCategoriesItem.points), 5)});

        statistics.emplace_back(s);
    }

    std::ofstream ofs{"statistics.csv"};
    if (ofs.is_open()) {
        for (const auto &statisticsValuesItem : statistics.front().values) {
            ofs << statisticsValuesItem.title.c_str() << " ";
        }
        ofs << std::endl;
        for (const auto& statisticsItem : statistics) {
            for (const auto &statisticsValuesItem : statisticsItem.values) {
                ofs << statisticsValuesItem.value.c_str() << " ";
            }
            ofs << std::endl;
        }
        ofs.close();
    }

    if (!statistics.empty()) {
        double yRow = 0.85;
        double xCol = 0.15;
        double colWidth = 0.1;
        for (const auto &statisticsValuesItem : statistics.front().values) {
            TLatex *t = new TLatex(xCol, yRow, statisticsValuesItem.title.c_str());
            t->SetTextAlign(22);   // 2 = center horizontally, 2 = center vertically
            t->SetTextSize(0.02);
            t->SetNDC();
            t->Draw();
            xCol += colWidth;
        }
        yRow -= 0.025;
        for (const auto& statisticsItem : statistics) {
            double xCol = 0.15;
            for (const auto &statisticsValuesItem : statisticsItem.values) {
                TLatex *t = new TLatex(xCol, yRow, statisticsValuesItem.value.c_str());
                t->SetTextColor(statisticsItem.color);
                t->SetTextAlign(22);   // 2 = center horizontally, 2 = center vertically
                t->SetTextSize(0.02);
                t->SetNDC();
                t->Draw();
                xCol += colWidth;
            }
            yRow -= 0.025;
        }
    }



    c_p.get()->Print(psName_p.c_str());
    c_p.get()->Print((psName_p + ']').c_str());
    c_p.get()->Close();

    {
        const std::string psName_p{"output_measurement.pdf"};
        std::unique_ptr<TCanvas> c_p{new TCanvas("c_p", "c_p", 1024, 960)};
        gPad->SetGrid();
        c_p.get()->Print((psName_p + '[').c_str());
        for (const auto &subCategoriesItem : subCategories) {
            if (subCategoriesItem.points.size() < 3) {
                continue;
            }
            std::cout << subCategoriesItem.title << " " << subCategoriesItem.points.size() << std::endl;
            auto itMin = std::max_element(subCategoriesItem.points.begin(), subCategoriesItem.points.end(),
                                      [](const Point& a, const Point& b) {
                                    return a.y > b.y;
                                      });
            auto itMax = std::max_element(subCategoriesItem.points.begin(), subCategoriesItem.points.end(),
                                   [](const Point& a, const Point& b) {
                                    return a.y < b.y;
                                   });
//            auto min{(*itMin).y * 0.5};
//            auto max{(*itMax).y * 1.5};

            auto min{-5.0};
            auto max{5.0};

            auto xMin = 0;
            auto xMax = subCategoriesItem.points.size() + 1;

            std::unique_ptr<TH2D> h2d_p{new TH2D("h2d_p", "h2d_p", 100, xMin, xMax, 100, min, max)};
            h2d_p.get()->SetStats(0);

            std::ostringstream ss;
            ss.str("");ss.clear();
            ss << subCategoriesItem.title << ";Meas (number);A_{pre}/#color[2]{A_{chem}} (%)";
            h2d_p.get()->SetTitle(ss.str().c_str());
            h2d_p.get()->Draw();

//            std::unique_ptr<TLine> dLine{new TLine(min, min, max, max)};
//            dLine.get()->Draw("SAME");
//            gr_p.get()->Draw("P");

            TGraph gr;
            TGraph gr_;
            double xx{0.0};
            for (const auto &pointsItem : subCategoriesItem.points) {
                ++xx;
                gr.SetPoint(xx - 1, xx, pointsItem.y - pointsItem.x);
                gr_.SetPoint(xx - 1, xx, pointsItem.x);
                gr.SetLineColor(kRed);
                gr_.SetLineColor(subCategoriesItem.color);
                gr.SetMarkerColor(kRed);
                gr_.SetMarkerColor(subCategoriesItem.color);
                gr.SetMarkerStyle(21);
                gr_.SetMarkerStyle(21);
                gr.SetMarkerSize(1.5);
                gr_.SetMarkerSize(1.5);
//                TLatex l(pointsItem.x, pointsItem.y + 1.25 * pointsItem.xErr, sampleToLabel(pointsItem.sample).c_str());
//                l.SetTextAngle(90);
//                l.SetTextAlign(12);
//                l.SetTextSize(0.02);
//            //        l.DrawClone("SAME");
//                TMarker m{xx, pointsItem.y, 21};
//                m.SetMarkerSize(1.5);
//                m.SetMarkerColor(subCategoriesItem.color);
//                m.DrawClone("SAME");
//                TMarker m_{xx, pointsItem.x, 21};
//                m_.SetMarkerSize(1.5);
//                m_.SetMarkerColor(kRed);
//                m_.DrawClone("SAME");
            }
            gr.Draw("PL SAME");
//            gr_.Draw("PL SAME");
            h2d_p->GetXaxis()->SetRangeUser(xMin, xMax);
            h2d_p->GetYaxis()->SetRangeUser(min, max);
            c_p.get()->Print(psName_p.c_str());
        }

        c_p.get()->Print((psName_p + ']').c_str());
        c_p.get()->Close();
    }
}

std::vector<Point> getPredicatedPointsByType(const std::map<std::string, Data> &data, const ChemResult::Type &type, TF1 *f) {
    std::vector<Point> points;
    for (const auto &[key, value] : data) {
        for (const auto &fr : value.fitResults) {
            std::optional<double> v;
            double err{0.0};
            switch (type) {
            case (ChemResult::Type::A):
                v = value.chemResult.a;
                err = 0.01;
                break;
            case (ChemResult::Type::W):
                v = value.chemResult.w;
                err = 0.01;
                break;
            }
            if (v.has_value()) {
                Point point;
                point.idx = value.idx;
                point.sample = key;
                point.category = value.category;
                point.subCategory = value.subCategory;
                point.chemResult = value.chemResult;
                point.x = getPredicatedValueByType(fr, type, f);
                point.xErr = getPredicatedValueByType(fr, type, f) * 0.01;
                point.y = v.value();
                point.yErr = err * v.value();
                point.fitResult = fr;
                points.push_back(point);
            }
        }
    }
    return points;
};

double strToDouble(std::string str);

std::vector<Data> getData(const std::string &fileName, const std::map<int, std::string> &columnElement) {
    std::ifstream ifs(fileName);
    if (!ifs.is_open()) {
        throw std::runtime_error("Can't open file \"" + fileName + "\"");
    }
    std::string line;

    std::vector<Data> data;
    getline(ifs, line);
    while (getline(ifs, line)) {
        try {
            auto strs{splitLineToStrs(line)};
            Data d;
            FitResult fR;
            for (const auto &[key, value] : columnElement) {
                fR.elementResults.push_back({value,
                                        strToDouble(strs.at(static_cast<unsigned int>(key))),
                                        strToDouble(strs.at(static_cast<unsigned int>(key))) * 0.01
                                       });
            }
            d.sample = strs.at(0);
            if (!strs.at(9).empty()) {
                d.category = static_cast<uint>(std::stoul(strs.at(9)));
            } else {
                d.category = 111;
            }
            auto str_a{strs.at(10)};
            d.chemResult.a = !str_a.empty() ? std::optional<double>(strToDouble(str_a)) : std::nullopt;
            auto str_w{strs.at(11)};
            d.chemResult.w = !str_w.empty() ? std::optional<double>(strToDouble(str_w)) : std::nullopt;
            if (!strs.at(13).empty()) {
                d.subCategory = static_cast<uint>(std::stoul(strs.at(13)));
            } else {
                d.subCategory = 111;
            }
            d.fitResults.push_back(fR);
            if (strs.at(15).empty() && d.subCategory != 111) {
                data.push_back(d);
            }
        } catch (const std::exception &e) {
            std::cout << "Error reading data from " << fileName << ": " << e.what() << std::endl;
        }
    }
    ifs.close();
    return data;

}
static std::optional<double> chemAKey(const Data& d) {
    return d.chemResult.a;   // already optional<double>
}

std::array<std::vector<Data>, 6>
divideInto6_A(const SubCategoryData& sc, double a_min, double a_max)
{
    std::array<std::vector<Data>, 6> buckets;
    const double step = (a_max - a_min) / 6.0;

    for (const auto& d : sc.data) {
        auto a = chemAKey(d);
        if (!a.has_value()) continue;
        if (*a < a_min || *a > a_max) continue;

        int idx = static_cast<int>((*a - a_min) / step);
        if (idx >= 6) idx = 5;
        if (idx < 0)  idx = 0;
        buckets[idx].push_back(d);
    }
    return buckets;
}

static std::optional<double> chemWKey(const Data& d) {
    return d.chemResult.w;   // already optional<double>
}

std::array<std::vector<Data>, 6>
divideInto6_W(const SubCategoryData& sc, double w_min, double w_max)
{
    std::array<std::vector<Data>, 6> buckets;
    const double step = (w_max - w_min) / 6.0;

    for (const auto& d : sc.data) {
        auto w = chemWKey(d);
        if (!w.has_value()) continue;
        if (*w < w_min || *w > w_max) continue;

        int idx = static_cast<int>((*w - w_min) / step);
        if (idx >= 6) idx = 5;
        if (idx < 0)  idx = 0;
        buckets[idx].push_back(d);
    }
    return buckets;
}

// Sample up to n random elements from src (without replacement)
static std::vector<Data>
sampleN(const std::vector<Data>& src, std::size_t n, std::mt19937& rng)
{
    std::vector<Data> out;
    const std::size_t take = std::min(n, src.size());
    out.reserve(take);

    if (take == src.size()) { out = src; return out; }

    std::vector<std::size_t> idx(src.size());
    for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;

    for (std::size_t i = 0; i < take; ++i) {
        std::uniform_int_distribution<std::size_t> dist(i, idx.size() - 1);
        std::swap(idx[i], idx[dist(rng)]);
        out.push_back(src[idx[i]]);
    }
    return out;
}

// Up to 8 random Data entries from each of the 6 buckets
std::vector<Data>
randomFromBuckets(const std::array<std::vector<Data>, 6>& buckets,
                  std::size_t perBucket = 8)
{
    static thread_local std::mt19937 rng{std::random_device{}()};

    std::vector<Data> rnd;
    rnd.reserve(buckets.size() * perBucket);
    for (const auto& b : buckets) {
        auto picked = sampleN(b, perBucket, rng);
        rnd.insert(rnd.end(),
                   std::make_move_iterator(picked.begin()),
                   std::make_move_iterator(picked.end()));
    }
    return rnd;
}

void calculateSubCategoryParameters(const std::string &fileName,
                                    const std::map<int, std::string> &columnElement,
                                    std::vector<SubCategoryData> &subCategoriesData,
                                    std::vector<SubCategoryParameters> &subCategoriesParameters,
                                    SubCategoryData &randomSubCategoryData) {
    auto data_{getData(fileName, columnElement)};

    for (size_t i{0}; i < subCategoriesData.size(); i++) {
        for (size_t j{0}; j < data_.size(); ++j) {
            if (std::find(subCategoriesData.at(i).flags.begin(), subCategoriesData.at(i).flags.end(), data_.at(j).subCategory) != subCategoriesData.at(i).flags.end()) {
                subCategoriesData.at(i).data.emplace_back(data_.at(j));
            }
        }
    }


    double a_min =  std::numeric_limits<double>::infinity();
    double a_max = -std::numeric_limits<double>::infinity();
    for (const auto& d : subCategoriesData.at(0).data) {
        if (d.chemResult.a) {
            a_min = std::min(a_min, *d.chemResult.a);
            a_max = std::max(a_max, *d.chemResult.a);
        }
    }

    auto buckets_A = divideInto6_A(subCategoriesData.at(0), a_min, a_max);
    auto rnd_A     = randomFromBuckets(buckets_A, 8);

    double w_min =  std::numeric_limits<double>::infinity();
    double w_max = -std::numeric_limits<double>::infinity();
    for (const auto& d : subCategoriesData.at(0).data) {
        if (d.chemResult.w) {
            w_min = std::min(w_min, *d.chemResult.w);
            w_max = std::max(w_max, *d.chemResult.w);
        }
    }

    auto buckets_W = divideInto6_W(subCategoriesData.at(0), w_min, w_max);
    auto rnd_W     = randomFromBuckets(buckets_W, 8);

    std::vector<Data> rnd;
    rnd.reserve(rnd_A.size() + rnd_W.size());

    std::unordered_set<std::string> seen;
    seen.reserve(rnd_A.size() + rnd_W.size());

    auto addUnique = [&](const std::vector<Data>& src) {
        for (const auto& d : src) {
            if (seen.insert(d.sample).second) {
                rnd.push_back(d);
            }
        }
    };

    addUnique(rnd_A);
    addUnique(rnd_W);

    std::ofstream ofs{"random.csv"};
    if (ofs.is_open()) {
        ofs << "fileName" << " " << "A" << " " << "W" << std::endl;
        for (const auto &rndItem : rnd) {
            ofs << rndItem.sample
                << " "
                << (rndItem.chemResult.a.has_value() ? rndItem.chemResult.a.value() : -1)
                << " "
                << (rndItem.chemResult.w.has_value() ? rndItem.chemResult.w.value() : -1)
                << std::endl;
        }
        ofs.close();
    }

    subCategoriesData.clear();

    subCategoriesData =
    {
        { "*", {4, 41, 42, 43, 44, 45, 46, 47, 48, 49, 410}, {} },
    };

    randomSubCategoryData.title = "random";
    randomSubCategoryData.flags = {4, 41, 42, 43, 44, 45, 46, 47, 48, 49, 410};
    randomSubCategoryData.data.insert(randomSubCategoryData.data.end(), rnd.begin(), rnd.end());


    for (size_t ic{0}; ic < subCategoriesData.size(); ic++) {

        subCategoriesData.at(ic).data.insert(subCategoriesData.at(ic).data.end(), rnd.begin(), rnd.end());
        std::cout << rnd.size() << std::endl;
        std::cout << "===================================" << std::endl;
        std::cout << subCategoriesData.at(ic).data.size() << std::endl;
    }


    std::vector<Point> points_;
    std::vector<Point> points_w_;

    for (size_t ic{0}; ic < subCategoriesData.size(); ic++) {
        std::map<std::string, Data> data;
        uint idx{0};
        for (const auto& d : subCategoriesData.at(ic).data) {
                data[d.sample] = d;
                data[d.sample].idx = idx;
                idx++;
        }
        std::map<std::string, Data> data_grad;
        for (const auto& [key, value] : data) {
                data_grad[key] = value;
        }

        std::cout << "!" << data_grad.size() << std::endl;


            std::vector<Point> points_a{getPointsByType(data_grad, ChemResult::Type::A)};
            std::vector<Point> points_w{getPointsByType(data_grad, ChemResult::Type::W)};
            for (auto &p : points_w) {
                p.x  = p.x + points_a.size();
            }

            std::vector<Point> points;
            points.insert(points.end(), points_a.cbegin(), points_a.cend());
            points.insert(points.end(), points_w.cbegin(), points_w.cend());

            for (const auto &p : points) {
                std::cout << p.sample << " " << p.x << " " << p.y;
                p.fitResult.print();
                std::cout << std::endl;
            }

            FitFunction1 fObj(points, points_a.size());
            std::unique_ptr<TF1> f{new TF1("f", fObj, points.front().x, points.back().x, 7)};

//            const std::vector<double> parameters = {
//                  1.55468e+00,
//                  7.55269e-01,
//                 -1.22767e+01,
//                  1.05060e+02,
//                  6.69100e-01,
//                  1.17662e+00,
//                  0.00000e+00
//            };

            const std::vector<double> parameters = {
            1.11315e+00,
            3.50684e-01,
           -8.04561e+00,
            1.13223e+02,
            1.01421e+00,
            1.19799e+00,
            1.32092e+00
            };

            auto setInitialParameters = [&parameters](TF1 *f){
                for (auto it{parameters.begin()}; it != parameters.end(); it++) {
                    f->SetParameter(std::distance(parameters.begin(), it), *it);
                }
            };
            setInitialParameters(f.get());

    //        f.get()->FixParameter(6, 0.0);

            std::unique_ptr<TGraphErrors> gr{new TGraphErrors(points.size())};


            for (size_t i{0}; i < points.size(); i++) {
                gr.get()->SetPoint(i, points.at(i).x, points.at(i).y);
                gr.get()->SetPointError(i, points.at(i).xErr, points.at(i).yErr);
            }

            gr.get()->SetMarkerSize(1.5);
            gr.get()->SetMarkerStyle(21);
            gr.get()->SetTitle(";N_{probe};[...A, ...W]");

            f.get()->SetNpx(10 * static_cast<int>(points.size()));

//            gr.get()->Fit(f.get(), "R");

            TMarker bM{points_a.back().x + 0.5, TMath::MinElement(gr.get()->GetN(), gr.get()->GetY()) + 5.0, 20};
            bM.SetMarkerSize(1.5);
            bM.SetMarkerColor(kGreen);
            const std::string psName{"output_" + subCategoriesData.at(ic).title + ".ps"};
            std::unique_ptr<TCanvas> c{new TCanvas("c", "c", 1024, 960)};
            gPad->SetGrid();
            c.get()->Print((psName + '[').c_str());
            gr.get()->Draw("APL");

            bM.DrawClone("SAME");
            c.get()->Print(psName.c_str());
            c.get()->Print((psName + ']').c_str());
            c.get()->Close();
            std::vector<Point> points_p_a{getPredicatedPointsByType(data, ChemResult::Type::A, f.get())};
            std::cout << "points_p_a ====== " <<  points_p_a.size() << std::endl;
            points_.insert(points_.end(), points_p_a.begin(), points_p_a.end());
            std::vector<double> parameters_vector(f->GetParameters(), f->GetParameters() + 7);
            subCategoriesParameters.emplace_back<SubCategoryParameters>({ subCategoriesData.at(ic).flags, parameters_vector });

            std::vector<Point> points_p_w{getPredicatedPointsByType(data, ChemResult::Type::W, f.get())};
            std::cout << "points_p_w ====== " <<  points_p_w.size() << std::endl;
            points_w_.insert(points_w_.end(), points_p_w.begin(), points_p_w.end());
    }

    for (const auto &item : subCategoriesParameters) {
        for (const auto &p : item.parameters) {
            std::cout << p << " ";
        }
        std::cout << std::endl;
    }

    std::cout << points_.size() << std::endl;

//        std::vector<Point> points_p_a{getPredicatedPointsByType(data, ChemResult::Type::A, f.get())};
//        std::vector<Point> points_p_w{getPredicatedPointsByType(data, ChemResult::Type::W, f.get())};


//        process(points_, ChemResult::Type::A);// !!!
//        process(points_w_, ChemResult::Type::W);// !!!
}

void calculateSubCategory(const std::string &fileName,
                          const std::map<int, std::string> &columnElement,
                          std::vector<SubCategoryData> &subCategoriesData,
                          const std::vector<SubCategoryParameters> &subCategoriesParameters,
                          const SubCategoryData &randomSubCategoryData) {
    auto data_{getData(fileName, columnElement)};

    for (size_t i{0}; i < subCategoriesData.size(); i++) {
        for (size_t j{0}; j < data_.size(); ++j) {
            if (std::find(subCategoriesData.at(i).flags.begin(), subCategoriesData.at(i).flags.end(), data_.at(j).subCategory) != subCategoriesData.at(i).flags.end()) {
                subCategoriesData.at(i).data.emplace_back(data_.at(j));
            }
        }
    }
    std::vector<Point> points_;
    std::vector<Point> points_random_;

    std::vector<Point> points_w_;
    std::vector<Point> points_random_w_;

    for (size_t ic{0}; ic < subCategoriesData.size(); ic++) {
        if (subCategoriesData.at(ic).data.empty()) {
            continue;
        }
//        //"cat40_43_1"
//                std::vector<double> parameters = {
//                1.10805e+00,
//                 4.42134e-01,
//                -7.24584e+00,
//                 9.29053e+01,
//                 7.87820e-01,
//                 9.70413e-01,
//                 8.19574e-01,
//            };
        //"cat40_43_2"
                 std::vector<double> parameters = {
                            1.11315e+00,
                            3.50684e-01,
                           -8.04561e+00,
                            1.13223e+02,
                            1.01421e+00,
                            1.19799e+00,
                            1.32092e+00,
                    };
//        std::vector<double> parameters =
//        {
//            1.10805e+00,
//                4.42134e-01,
//                -7.24584e+00,
//                9.29053e+01,
//                7.87820e-01,
//                9.70413e-01,
//                8.19574e-01,
//        };
//         std::vector<double> parameters;
//         for (size_t ip{0}; ip < subCategoriesParameters.size(); ip++) {
//             bool r = std::any_of(subCategoriesData.at(ic).flags.begin(), subCategoriesData.at(ic).flags.end(), [&](const auto& x) {
//                 return std::find(subCategoriesParameters.at(ip).flags.begin(), subCategoriesParameters.at(ip).flags.end(), x) != subCategoriesParameters.at(ip).flags.end();
//             });
//             if (r) {
//                 parameters.assign(subCategoriesParameters.at(ip).parameters.begin(), subCategoriesParameters.at(ip).parameters.end());
//             }
//         }
        if (parameters.empty()) {
            continue;
        }

        std::map<std::string, Data> data;
        uint idx{0};
        for (const auto& d : subCategoriesData.at(ic).data) {
            data[d.sample] = d;
            data[d.sample].idx = idx;
            idx++;
        }
        std::map<std::string, Data> data_grad;
        for (const auto& [key, value] : data) {
            data_grad[key] = value;
        }

        std::vector<Point> points_a{getPointsByType(data_grad, ChemResult::Type::A)};
        std::vector<Point> points_w{getPointsByType(data_grad, ChemResult::Type::W)};
        for (auto &p : points_w) {
            p.x  = p.x + points_a.size();
        }

        std::vector<Point> points;
        points.insert(points.end(), points_a.cbegin(), points_a.cend());
        points.insert(points.end(), points_w.cbegin(), points_w.cend());

        for (const auto &p : points) {
            std::cout << p.sample << " " << p.x << " " << p.y;
            p.fitResult.print();
            std::cout << std::endl;
        }

        FitFunction1 fObj(points, points_a.size());
        std::unique_ptr<TF1> f{new TF1("f", fObj, points.front().x, points.back().x, 7)};

        auto setInitialParameters = [&parameters](TF1 *f){
            for (auto it{parameters.begin()}; it != parameters.end(); it++) {
                f->SetParameter(std::distance(parameters.begin(), it), *it);
            }
        };
        setInitialParameters(f.get());
        if (ic == 0) {
            std::map<std::string, Data> data;
            uint idx{0};
            for (const auto& d : randomSubCategoryData.data) {
                data[d.sample] = d;
                data[d.sample].idx = idx;
                idx++;
            }
            std::vector<Point> points_random{getPredicatedPointsByType(data, ChemResult::Type::A, f.get())};
            points_random_.insert(points_.end(), points_random.begin(), points_random.end());
            std::vector<Point> points_random_w{getPredicatedPointsByType(data, ChemResult::Type::W, f.get())};
            points_random_w_.insert(points_w_.end(), points_random_w.begin(), points_random_w.end());
        }
        std::vector<Point> points_p_a{getPredicatedPointsByType(data, ChemResult::Type::A, f.get())};
        std::cout << "points_p_a ====== " <<  points_p_a.size() << std::endl;
        points_.insert(points_.end(), points_p_a.begin(), points_p_a.end());
        std::vector<Point> points_p_w{getPredicatedPointsByType(data, ChemResult::Type::W, f.get())};
        std::cout << "points_p_w ====== " <<  points_p_w.size() << std::endl;
        points_w_.insert(points_w_.end(), points_p_w.begin(), points_p_w.end());
    }



    process(points_, ChemResult::Type::A, points_random_);// !!!
//    process(points_w_, ChemResult::Type::W, points_random_w_);// !!!
}

int main()
{
    TVirtualFitter::SetDefaultFitter("Minuit");

    const std::string fileName{"stroy_all/OF_data.all_new_marking.csv"};
    std::cout << fileName << std::endl;

    const std::map<int, std::string> columnElement {
         {1, "Al"},
         {2, "C"},
         {3, "N"},
         {4, "O"},
         {5, "Si"},
    };

    std::vector<SubCategoryData> subCategoriesData
    {
        { "4", {4, 41, 42, 43, 44, 45, 46, 47, 48, 49, 410}, {} },
//        { "1", {1}, {} },
//        { "3", {3}, {} },
//        { "4", {4, 45, 48, 410}, {} },
//        { "6", {6}, {} },
//        { "41", {41}, {} },
//        { "42", {42}, {} },
//        { "43", {43}, {} },
//        { "44", {44}, {} },
////        { "45", {45}, {} },
//        { "46", {46}, {} },
//        { "47", {47}, {} },
////        { "48", {48}, {} },
//        { "49", {49}, {} },
//        { "51", {51}, {} },
//        { "52", {52}, {} },
//        { "53", {53}, {} },
//        { "54", {54}, {} },
////        { "410", {410}, {} },
    };

    std::vector<SubCategoryParameters> subCategoriesParameters;

    SubCategoryData randomSubCategoryData;
    calculateSubCategoryParameters(fileName, columnElement, subCategoriesData, subCategoriesParameters, randomSubCategoryData);

    if (subCategoriesParameters.empty()) {
        std::cout << "subCategoriesParameters is empty" << std::endl;
        return 1;
    }

    for (const auto &item : subCategoriesParameters) {
        for (const auto &p : item.parameters) {
            std::cout << p << " ";
        }
        std::cout << std::endl;
    }

//    const std::string fileName_check{"stroy_all/OF_data.cat4_ZI_new_marking.csv"};
    const std::string fileName_check{"stroy_all/OF_data.all_new_marking_check.csv"};
//    const std::string fileName_check{"stroy_all/OF_data.Б7-2.csv"};
    std::cout << fileName_check << std::endl;

    std::vector<SubCategoryData> subCategoriesDataCheck
        {
//        { "4", {4, 41, 42, 43, 44, 45, 46, 47, 48, 49, 410}, {} },
        { "4", {46, 47, 410}, {} },
//        { "4", {4, 41, 42, 43, 44, 45, 48, 49}, {} },
//        { "1", {1}, {} },
//        { "3", {3}, {} },
//        { "4", {4, 45, 48, 410}, {} },
//        { "6", {6}, {} },
//        { "41", {41}, {} },
//        { "42", {42}, {} },
//        { "43", {43}, {} },
//        { "44", {44}, {} },
////        { "45", {45}, {} },
//        { "46", {46}, {} },
//        { "47", {47}, {} },
////        { "48", {48}, {} },
//        { "49", {49}, {} },
//        { "51", {51}, {} },
//        { "52", {52}, {} },
//        { "53", {53}, {} },
//        { "54", {54}, {} },
////        { "410", {410}, {} },
         };

    calculateSubCategory(fileName_check, columnElement, subCategoriesDataCheck, subCategoriesParameters, randomSubCategoryData);



//    std::cout << points_.size() << std::endl;

//        std::vector<Point> points_p_a{getPredicatedPointsByType(data, ChemResult::Type::A, f.get())};
//        std::vector<Point> points_p_w{getPredicatedPointsByType(data, ChemResult::Type::W, f.get())};


//        process(points_, ChemResult::Type::A);// !!!
//        process(points_p_w, ChemResult::Type::W);

    //!!!

//        std::regex m_r{R"(sample(115|115_\d+))"};

//        auto data_r{getData(fileName, columnElement, data_chem_cat_5, m_r)};

//        for (const auto &[key, value] : data_r) {
//            std::cout << key << " ";
//            value.print();
//            std::cout << std::endl;
//        }

//        std::vector<Point> points_r_a{getPredicatedPointsByType(data_r, ChemResult::Type::A, f.get())};
//        std::vector<Point> points_r_w{getPredicatedPointsByType(data_r, ChemResult::Type::W, f.get())};

//        std::cout << "RepA=" << calculateStdAbsRep(points_r_a) << ::std::endl;
//        std::cout << "RepW=" << calculateStdAbsRep(points_r_w) << ::std::endl;

//    }
//    catch (const my_error& err)
//    {
//        std::cout << "Error: " << err.what() << std::endl;
//    }
//    catch (const std::exception& err)
//    {
//        std::cout << "Error: " << err.what() << std::endl;
//    }
    return 0;
}



double strToDouble(std::string str)
{
    double d;
    std::stringstream ss(str);
    ss >> d;
    if (ss.fail()) {
        throw my_error("Can\'t convert: " + str);
    }
    return d;
}

//std::vector<std::string>splitLineToStrs(const std::string &line)
//{
//    std::stringstream ss(line);
//    std::string str;
//    std::vector<std::string> strs;
//    while (ss >> str) {
//        strs.push_back(str);
//    }
//    return strs;
//}

std::map<std::string, Data> getData(const std::string &fileName,
                          const std::map<int, std::string> &columnElement,
                          const std::map<std::string, ChemResult> &chem,
                          const std::regex &pattern)
{
    std::ifstream ifs(fileName);
    if (!ifs.is_open()) {
        throw my_error("Can't open file \"" + fileName + "\"");
    }
    std::string line;

    std::map<std::string, Data> d;

    while (getline(ifs, line)) {
        auto strs{splitLineToStrs(line)};
        try {
            auto it = std::find_if(chem.begin(), chem.end(), [&strs, &pattern] (std::pair<std::string, ChemResult> chemItem){
                return strs.at(0).find(chemItem.first) != std::string::npos && std::regex_search(strs.at(0), pattern);
            });

            if (it != chem.end()) {
                std::cout << strs.at(0) << std::endl;
                FitResult fR;
                for (const auto &[key, value] : columnElement)
                {
                    fR.elementResults.push_back({value,
                                            strToDouble(strs.at(static_cast<unsigned int>(key))),
                                            strToDouble(strs.at(static_cast<unsigned int>(key + 1)))
                                           });
                }
                const auto &[key, value] = *it;
                d[key].chemResult.a = value.a;
                d[key].chemResult.w = value.w;
                d[key].fitResults.push_back(fR);
            }
        }  catch (...) {
            std::cout << "Error adding e to data";
        }
    }
    ifs.close();
    return d;
}

