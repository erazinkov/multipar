#ifndef UTILS_H
#define UTILS_H

#include <iostream>
#include <sstream>
#include <vector>
#include <iomanip>

static std::string trim(const std::string& s) {
    size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

static std::vector<std::string> splitCSV(const std::string& line) {
    std::vector<std::string> out;
    std::string cur;
    bool inQuotes = false;
    for (size_t i = 0; i < line.size(); ++i) {
        char c = line[i];
        if (inQuotes) {
            if (c == '"') {
                if (i + 1 < line.size() && line[i + 1] == '"') { // escaped quote
                    cur.push_back('"');
                    ++i;
                } else {
                    inQuotes = false;
                }
            } else {
                cur.push_back(c);
            }
        } else {
            if (c == ';') {
                out.push_back(cur);
                cur.clear();
            } else if (c == '"') {
                inQuotes = true;
            } else {
                cur.push_back(c);
            }
        }
    }
    out.push_back(cur);
    return out;
}

static double parseDouble(const std::string& s, const std::string& ctx) {
    std::string t = trim(s);
    if (t.empty()) throw std::runtime_error("Empty numeric field: " + ctx);
    size_t pos = 0;
    try {
        double v = std::stod(t, &pos);
        if (pos != t.size()) throw std::runtime_error("Invalid number: '" + s + "' at " + ctx);
        return v;
    } catch (const std::exception&) {
        throw std::runtime_error("Invalid number: '" + s + "' at " + ctx);
    }
}

static int parseInt(const std::string& s, const std::string& ctx) {
    std::string t = trim(s);
    if (t.empty()) throw std::runtime_error("Empty integer field: " + ctx);
    size_t pos = 0;
    try {
        int v = std::stoi(t, &pos);
        if (pos != t.size()) throw std::runtime_error("Invalid integer: '" + s + "' at " + ctx);
        return v;
    } catch (const std::exception&) {
        throw std::runtime_error("Invalid integer: '" + s + "' at " + ctx);
    }
}

static std::string doubleToString(double value, int precision = 2) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(precision) << value;
    return oss.str();
};

std::vector<std::string> splitLineToStrs(const std::string& line) {
    std::vector<std::string> result;
    std::stringstream ss(line);
    std::string field;
    while (std::getline(ss, field, ';')) {
        result.push_back(field);
    }

    if (!line.empty() && line.back() == ';') {
        result.push_back("");
    }

    return result;
};


#endif // UTILS_H
