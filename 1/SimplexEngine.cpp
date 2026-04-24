#include "SimplexEngine.h"
#include <sstream>
#include <algorithm>

SimplexEngine::SimplexEngine(const std::string& filename) {
    std::ifstream file(filename);
    if (!file) {
        throw std::runtime_error("File not found.");
    }

    std::string line;

    // Читаем первую строку: количество переменных и количество ограничений
    std::getline(file, line);
    std::istringstream iss_first(line);
    iss_first >> mate.cols >> mate.rows;
    mate = Matrix(mate.rows, mate.cols);

    r = mate.rows;
    r2 = mate.rows;
    c = mate.cols;
    c2 = mate.cols;

    // Читаем матрицу A и ограничения
    for (int i = 0; i < mate.rows; ++i) {
        std::getline(file, line);
        std::istringstream iss(line);

        // Читаем коэффициенты
        for (int j = 0; j < mate.cols; ++j) {
            iss >> mate.data[i][j];
        }

        // Читаем оператор
        std::string op;
        iss >> op;

        if (op == "=") operators.push_back(1);
        else if (op == "<") operators.push_back(2);
        else if (op == ">") operators.push_back(3);
        else if (op == "<=") operators.push_back(4);
        else if (op == ">=") operators.push_back(5);

        // Читаем правую часть
        double restriction;
        iss >> restriction;
        restrictions.push_back(restriction);
    }

    mate_copy = mate;
    operators_copy = operators;
    restrictions_copy = restrictions;

    // Читаем ограничения на знак переменных
    std::getline(file, line);
    std::istringstream iss_sign(line);
    positive_coefs.clear();
    for (int j = 0; j < mate.cols; ++j) {
        int iszero;
        iss_sign >> iszero;
        if (iszero == 1) {
            positive_coefs.push_back(j);
        }
    }
    positive_coefs_copy = positive_coefs;

    // Читаем тип задачи
    std::getline(file, line);
    taskType = line;
    taskType_copy = taskType;

    // Читаем коэффициенты целевой функции и свободный член
    std::getline(file, line);
    std::istringstream iss_func(line);
    function.clear();
    for (int j = 0; j < mate.cols; ++j) {
        double coef;
        iss_func >> coef;
        function.push_back(coef);
    }
    iss_func >> function_constant;

    function_copy = function;
    function_constant_copy = function_constant;
}

void SimplexEngine::printData(const Matrix& mate, const std::vector<int>& operators,
    const std::vector<double>& function, const std::vector<double>& restrictions,
    const std::vector<int>& positive_coefs, const double& function_constant) const {
    std::cout << "Restrictions matrix:\n";
    int width = 8;

    for (int i = 0; i < mate.rows; i++) {
        for (int j = 0; j < mate.cols; j++) {
            std::cout << std::setw(width) << std::fixed << std::setprecision(2) << mate.data[i][j] << " ";
        }

        if (operators[i] == 1) std::cout << " = ";
        else if (operators[i] == 2) std::cout << " < ";
        else if (operators[i] == 3) std::cout << " > ";
        else if (operators[i] == 4) std::cout << " <= ";
        else if (operators[i] == 5) std::cout << " >= ";

        if (operators[i] != 0) std::cout << std::setw(width) << restrictions[i];
        std::cout << std::endl;
    }

    std::cout << "Target function:\n";
    for (double f : function) std::cout << std::setw(width) << std::fixed << std::setprecision(2) << f << " ";
    std::cout << " + constant: " << std::setw(width) << function_constant << std::endl;

    std::cout << "Positive coefficients:\n";
    for (int pos : positive_coefs) std::cout << std::setw(5) << pos + 1 << " ";
    std::cout << std::endl;

    std::cout << "Task type: " << taskType << std::endl;
    std::cout << "\n" << std::endl;
}

void SimplexEngine::Canonize(std::vector<double>& canon_function, std::vector<double>& canon_restrictions,
    Matrix& canon_matrix, std::vector<int>& canon_operators,
    std::vector<int>& canon_positive_coefs, std::vector<int>& canon_negative_coefs,
    std::vector<std::pair<int, int>>& canon_expanded_vars,
    std::vector<int>& canon_basis_ex, std::vector<double>& canon_leq_column,
    double& canon_function_constant, std::vector<int>& canon_leq,
    const std::string& canon_TaskType, const bool& isDouble, const bool& v) {

    std::cout << "--------------------------------------------------------------------------------------------" << std::endl;

    if (!isDouble) {
        if (v) std::cout << "Simplex Problem Canonization" << std::endl;
        if (v) std::cout << "Number of coefficients with no restrictions: " << canon_matrix.rows - canon_positive_coefs.size() << std::endl;
        for (int i = 0; i < canon_restrictions.size(); i++) {
            if (canon_restrictions[i] < 0) {
                canon_matrix.mulRow(i, -1);
                canon_restrictions[i] *= -1;
                if (canon_operators[i] == 4) {
                    canon_operators[i] = 5;
                }
                else if (canon_operators[i] == 5) {
                    canon_operators[i] = 4;
                }
                else {
                    continue;
                }
            }
        }
    }

    // Обработка переменных без ограничений
    if (canon_matrix.cols - canon_positive_coefs.size() != 0) {
        if (v) std::cout << "Adding the necessary number of columns and copying them:\n";

        // Находим индексы переменных без ограничений
        canon_negative_coefs.resize(0);
        for (int i = 0; i < canon_matrix.cols; i++) {
            bool found = false;
            for (int j = 0; j < canon_positive_coefs.size(); j++) {
                if (canon_positive_coefs[j] == i) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                canon_negative_coefs.push_back(i);
            }
        }

        if (v) {
            std::cout << "Number of coefficients with no restrictions: ";
            for (auto j : canon_negative_coefs) std::cout << j + 1 << " ";
            std::cout << std::endl;
        }

        // Сохраняем пары для восстановления решения
        canon_expanded_vars.clear();
        for (auto j : canon_negative_coefs) {
            canon_expanded_vars.push_back({ j, 0 });
        }

        // Добавляем дополнительные столбцы для переменных без ограничений
        for (int i = 0; i < canon_negative_coefs.size(); i++) {
            canon_matrix.addColumn(1);
            canon_matrix.copyColumn(canon_negative_coefs[i], canon_matrix.cols - 1, -1);
            canon_function.push_back((-1) * canon_function[canon_negative_coefs[i]]);
            canon_positive_coefs.push_back(canon_matrix.cols - 1);
            canon_expanded_vars[i].second = canon_matrix.cols - 1;
        }

        if (v) printData(canon_matrix, canon_operators, canon_function, canon_restrictions, canon_positive_coefs, canon_function_constant);
    }

    if (v) std::cout << "-----------------------------------------------------------------------------" << std::endl;

    std::vector<int> canon_ineq_coefs;
    if (!isDouble) {
        for (int i = 0; i < canon_operators.size(); i++) {
            if (canon_operators[i] == 4) {
                canon_leq.push_back(1);
            }
            else {
                canon_leq.push_back(0);
            }
            if (canon_operators[i] == 4 || canon_operators[i] == 5) {
                canon_ineq_coefs.push_back(i);
            }
        }
    }
    else {
        for (int i = 0; i < canon_operators.size(); i++) {
            if (canon_operators[i] == 4 || canon_operators[i] == 5) {
                canon_ineq_coefs.push_back(i);
            }
        }
    }

    // Добавление slack/surplus переменных
    for (int i = 0; i < canon_ineq_coefs.size(); i++) {
        canon_matrix.addColumn(1);
        if (canon_operators[canon_ineq_coefs[i]] == 4) {
            canon_matrix.data[canon_ineq_coefs[i]][canon_matrix.cols - 1] = 1;
            canon_basis_ex.push_back(canon_matrix.cols - 1);
            canon_leq_column.push_back(canon_matrix.cols - 1); // Исправлено: сохраняем индекс, а не кол-во
        }
        else if (canon_operators[canon_ineq_coefs[i]] == 5) {
            canon_matrix.data[canon_ineq_coefs[i]][canon_matrix.cols - 1] = -1;
        }
        canon_operators[canon_ineq_coefs[i]] = 1;
        canon_positive_coefs.push_back(canon_matrix.cols - 1);
        canon_function.push_back(0);
        if (v) printData(canon_matrix, canon_operators, canon_function, canon_restrictions, canon_positive_coefs, canon_function_constant);
    }

    if (isDouble) {
        if (!canon_TaskType.compare("max")) {
            for (int i = 0; i < canon_function.size(); i++) {
                canon_function[i] *= -1;
            }
        }
        for (int i = 0; i < canon_restrictions.size(); i++) {
            if (canon_restrictions[i] < 0) {
                canon_matrix.mulRow(i, -1);
                canon_restrictions[i] *= -1;
                if (canon_operators[i] == 4) canon_operators[i] = 5;
                else if (canon_operators[i] == 5) canon_operators[i] = 4;
                else continue;
            }
        }
    }
}

void SimplexEngine::artificialBasis(Matrix& artificial_mate, std::vector<int>& artificial_leq,
    std::vector<int>& artificial_basis_ex, std::vector<double>& artificial_function,
    std::vector<int>& artificial_artificial_basis,
    std::vector<int>& artificial_positive_coefs,
    const std::vector<int>& artificial_operators,
    const std::vector<double>& artificial_restrictions,
    const double& artificial_function_constant, const double& v) {

    for (int i = 0; i < artificial_leq.size(); i++) {
        if (artificial_leq[i] == 0) {
            artificial_mate.addColumn(1);
            artificial_mate.data[i][artificial_mate.cols - 1] = 1;
            artificial_basis_ex.push_back(artificial_mate.cols - 1);
            artificial_artificial_basis.push_back(artificial_mate.cols - 1);
            artificial_function.push_back(N);
            artificial_positive_coefs.push_back(artificial_mate.cols - 1);
        }
    }

    if (v) std::cout << "==================== Construction of artificial basis ====================" << std::endl;
    if (v) printData(artificial_mate, artificial_operators, artificial_function, artificial_restrictions, artificial_positive_coefs, artificial_function_constant);
    if (v) std::cout << "List of basis vectors: ";
    for (int i : artificial_basis_ex) {
        if (v) std::cout << i + 1 << " ";
    }
    if (v) std::cout << std::endl;
}