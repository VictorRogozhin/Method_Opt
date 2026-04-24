#include "SimplexSolver.h"
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <cmath>

SimplexSolver::SimplexSolver(const std::vector<double>& function_orig,
    const std::vector<double>& restrictions_orig,
    const std::vector<int>& operators_orig,
    const std::string& taskType_orig,
    const Matrix& mate_orig,
    SimplexEngine* engine,
    const std::vector<int>& positive_coefs_orig,
    const double& function_constant_orig,
    const bool& isDouble_orig,
    const bool& verbose_orig) :
    function(function_orig),
    restrictions(restrictions_orig),
    operators(operators_orig),
    taskType(taskType_orig),
    mate(mate_orig),
    method(engine),
    positive_coefs(positive_coefs_orig),
    function_constant(function_constant_orig),
    isDouble(isDouble_orig),
    v(verbose_orig) {};

void SimplexSolver::SolveDouble() {
    if (v) method->printData(mate, operators, function, restrictions, positive_coefs, function_constant);
    if (v) std::cout << "=================================== Double Task Preparation ===================================" << std::endl;

    // Сохраняем исходные данные до изменений
    std::vector<int> original_operators = operators;
    std::vector<int> original_positive_coefs = positive_coefs;
    std::vector<int> original_negative_coefs = negative_coefs; // важно: negative_coefs должен быть vector<int>
    std::vector<double> original_restrictions = restrictions;
    std::vector<double> original_function = function;
    std::string original_taskType = taskType;

    // 1. Приведение неравенств к виду, удобному для двойственной задачи
    if (v) std::cout << "Changing the inequality sign, by multiplying the row by -1" << std::endl;
    if (original_taskType == "max") {
        for (int i = 0; i < original_operators.size(); i++) {
            if (original_operators[i] == 5) { // ">="
                mate.mulRow(i, -1);
                original_restrictions[i] *= -1;
                original_operators[i] = 4;    // становится "<="
            }
        }
        taskType = "min";
        if (v) method->printData(mate, operators, function, restrictions, positive_coefs, function_constant);
    }
    else if (original_taskType == "min") {
        for (int i = 0; i < original_operators.size(); i++) {
            if (original_operators[i] == 4) { // "<="
                mate.mulRow(i, -1);
                original_restrictions[i] *= -1;
                original_operators[i] = 5;    // становится ">="
            }
        }
        taskType = "max";
        if (v) method->printData(mate, operators, function, restrictions, positive_coefs, function_constant);
    }

    // 2. Транспонирование матрицы ограничений
    if (v) std::cout << "\n\nTransposing the restrictions matrix" << std::endl;
    mate.transpose();

    // 3. Обмен правых частей и коэффициентов целевой функции
    std::vector<double> temp_restrictions = original_restrictions;
    restrictions = original_function;      // теперь restrictions – бывшие коэффициенты ЦФ
    function = temp_restrictions;          // теперь function – бывшие правые части
    function_constant = 0.0;               // свободный член в двойственной задаче отсутствует

    // 4. Построение operators для двойственной задачи (типы ограничений)
    operators.clear();
    // Количество строк в mate теперь равно числу исходных переменных
    for (int j = 0; j < mate.rows; ++j) {
        if (std::find(original_positive_coefs.begin(), original_positive_coefs.end(), j) != original_positive_coefs.end()) {
            operators.push_back(4);        // исходная переменная x_j >= 0 → ограничение двойственной задачи "<="
        }
        else if (std::find(original_negative_coefs.begin(), original_negative_coefs.end(), j) != original_negative_coefs.end()) {
            operators.push_back(5);        // исходная переменная x_j <= 0 → ограничение двойственной задачи ">="
        }
        else {
            operators.push_back(1);        // исходная переменная свободная → ограничение двойственной задачи "="
        }
    }

    // 5. Построение positive_coefs и negative_coefs для двойственной задачи (знаки переменных)
    positive_coefs.clear();
    negative_coefs.clear();
    // Количество переменных двойственной задачи = число исходных ограничений
    for (int i = 0; i < original_operators.size(); ++i) {
        if (original_operators[i] == 4) {       // исходное ограничение "<="
            negative_coefs.push_back(i);         // двойственная переменная y_i <= 0
        }
        else if (original_operators[i] == 5) {  // исходное ограничение ">="
            positive_coefs.push_back(i);         // двойственная переменная y_i >= 0
        }
        // else if (original_operators[i] == 1) – свободная переменная, не добавляем никуда
    }

    // 6. Приведение правых частей (restrictions) к неотрицательным
    for (int i = 0; i < operators.size(); ++i) {
        if (i < restrictions.size() && restrictions[i] < 0) {
            restrictions[i] *= -1;
            mate.mulRow(i, -1);
            // При умножении строки на -1 тип ограничения меняется на противоположный
            if (operators[i] == 4) operators[i] = 5;
            else if (operators[i] == 5) operators[i] = 4;
            // Если оператор 1 (=), остаётся =
        }
    }

    // 7. Формирование вектора leq (для искусственного базиса)
    leq.clear();
    for (int i = 0; i < operators.size(); ++i) {
        leq.push_back(operators[i] == 4 ? 1 : 0);
    }

    if (v) {
        std::cout << std::setw(5) << "Columns where the inequality is of <= type";
        for (auto i : leq) {
            std::cout << std::setw(5) << i << " ";
        }
        std::cout << std::endl;
        method->printData(mate, operators, function, restrictions, positive_coefs, function_constant);
    }
}
void SimplexSolver::Solve() {
    // Сохраняем исходные данные
    int original_var_count = method->c;
    int original_restrictions_count = method->r;
    std::vector<std::pair<int, int>> expanded_vars_copy;
    std::vector<double> final_solution;

    try {
        if (v) {
            std::cout << "\n========== STARTING SIMPLEX SOLVER ==========" << std::endl;
            std::cout << "Original variables count: " << original_var_count << std::endl;
            std::cout << "Original restrictions count: " << original_restrictions_count << std::endl;
        }

        if (isDouble) {
            SolveDouble();
        }

        // Канонизация
        method->Canonize(function, restrictions, mate, operators, positive_coefs,
            negative_coefs, expanded_vars, basis_ex, leq_column,
            function_constant, leq, taskType, isDouble, v);

        // Сохраняем expanded_vars для восстановления
        expanded_vars_copy = expanded_vars;

        if (v) {
            std::cout << "After canonization - matrix size: " << mate.rows << "x" << mate.cols << std::endl;
            std::cout << "Basis_ex size: " << basis_ex.size() << std::endl;
        }

        // Искусственный базис
        method->artificialBasis(mate, leq, basis_ex, function, artificial_basis,
            positive_coefs, operators, restrictions, function_constant, v);

        // Подготовка к симплекс-методу
        long stop_counter = 1000; // Упрощаем максимальное число итераций

        if (v) std::cout << "====================================================================\nExpressing the artificial variables:" << std::endl;

        int checkmark = 0;

        // Изменяем знаки функции для минимизации
        std::vector<double> func_copy = function;
        for (int i = 0; i < func_copy.size(); i++) {
            func_copy[i] *= -1;
        }
        func_copy.push_back(0);

        // Копии для работы
        Matrix mat_copy = mate;
        std::vector<double> right_copy = restrictions;
        std::vector<double> func = func_copy;
        std::vector<int> basis = basis_ex;

        if (v) std::cout << std::fixed << std::setprecision(2);
        int iterator = 0;

        // Основной цикл симплекс-метода
        while (!checkmark && iterator < stop_counter) {
            checkmark = 1;

            if (iterator == 0 && !artificial_basis.empty()) {
                // Первая итерация - обработка искусственных переменных
                std::vector<std::vector<double>> new_coefs;

                for (int i = 0; i < artificial_basis.size(); i++) {
                    if (v) std::cout << "x_" << artificial_basis[i] + 1 << "= ";
                    std::vector<double> current_coeffs;

                    int row = -1;
                    for (int j = 0; j < mat_copy.rows; j++) {
                        if (j < mat_copy.rows && artificial_basis[i] < mat_copy.cols) {
                            if (std::abs(mat_copy.data[j][artificial_basis[i]] - 1.0) < 1e-10) {
                                row = j;
                                break;
                            }
                        }
                    }

                    if (row != -1 && row < right_copy.size()) {
                        current_coeffs.push_back(right_copy[row]);
                        for (int j = 0; j < mat_copy.cols; j++) {
                            if (j < mat_copy.cols && std::find(artificial_basis.begin(), artificial_basis.end(), j) == artificial_basis.end()) {
                                if (!current_coeffs.empty() && j != 0) if (v) std::cout << " + ";
                                if (v) std::cout << -mat_copy.data[row][j] << "x_" << j + 1;
                                current_coeffs.push_back(-mat_copy.data[row][j]);
                            }
                        }
                        if (v) std::cout << std::endl;
                        new_coefs.push_back(current_coeffs);
                    }
                }

                // Обновляем функцию с учетом искусственных переменных
                for (int i = 0; i < new_coefs.size(); i++) {
                    if (!new_coefs[i].empty() && func.size() > 0) {
                        func[func.size() - 1] += N * new_coefs[i][0];
                        for (int j = 1; j < new_coefs[i].size(); j++) {
                            if (j - 1 < func.size() - 1) {
                                func[j - 1] -= new_coefs[i][j] * N;
                            }
                        }
                    }
                }

                // Обнуляем коэффициенты при искусственных переменных
                for (auto i : artificial_basis) {
                    if (i < func.size()) {
                        func[i] = 0;
                    }
                }

                if (v) {
                    std::cout << "========================================================="
                        << " iteration " << iterator + 1
                        << " ============================================================================"
                        << std::endl;
                    method->printData(mat_copy, operators, func, right_copy, positive_coefs, function_constant);
                }
            }
            else {
                // Стандартная итерация симплекс-метода

                // Поиск ведущего столбца
                double max_coef = -1e100;
                int lead_col = -1;
                for (int i = 0; i < func.size() - 1; i++) {
                    if (i < func.size() - 1 && func[i] > max_coef + 1e-10) {
                        max_coef = func[i];
                        lead_col = i;
                    }
                }

                if (lead_col == -1 || max_coef <= 1e-6) {
                    break;
                }

                if (v) std::cout << "The number of the leading column: " << lead_col + 1 << "\n";

                // Поиск ведущей строки
                double min_ratio = 1e100;
                int lead_row = -1;

                for (int i = 0; i < right_copy.size(); i++) {
                    if (i < mat_copy.rows && lead_col < mat_copy.cols && std::abs(mat_copy.data[i][lead_col]) > 1e-10) {
                        double ratio = right_copy[i] / mat_copy.data[i][lead_col];
                        if (ratio >= -1e-10 && ratio < min_ratio) {
                            min_ratio = ratio;
                            lead_row = i;
                        }
                    }
                }

                if (lead_row == -1) {
                    throw std::runtime_error("The target function is unlimited.");
                }

                if (v) {
                    double pivot = mat_copy.data[lead_row][lead_col];
                    std::cout << "The number of the row with the minimum ratio: " << lead_row + 1 << std::endl;
                    std::cout << "Leading element: " << std::setprecision(2) << pivot
                        << "[" << lead_row + 1 << "]"
                        << "[" << lead_col + 1 << "]" << std::endl;
                    std::cout << "Replacing the basis vector from " << lead_row + 1
                        << " to " << lead_col + 1 << std::endl;
                }

                // Обновляем базис
                if (lead_row < basis.size()) {
                    basis[lead_row] = lead_col;
                }

                if (v) {
                    std::cout << "Basis vectors: ";
                    for (auto i : basis) {
                        std::cout << i + 1 << " ";
                    }
                    std::cout << std::endl;
                    std::cout << "========================================================="
                        << " Iteration " << iterator + 1
                        << " ============================================================================"
                        << std::endl;
                }

                // Нормализация ведущей строки
                double pivot = mat_copy.data[lead_row][lead_col];
                if (std::abs(pivot) > 1e-10) {
                    // Делим ведущую строку на ведущий элемент
                    double inv_pivot = 1.0 / pivot;
                    for (int j = 0; j < mat_copy.cols; j++) {
                        mat_copy.data[lead_row][j] *= inv_pivot;
                    }
                    right_copy[lead_row] *= inv_pivot;

                    // Обновляем остальные строки
                    for (int i = 0; i < mat_copy.rows; i++) {
                        if (i != lead_row && i < mat_copy.rows && lead_col < mat_copy.cols && std::abs(mat_copy.data[i][lead_col]) > 1e-10) {
                            double factor = mat_copy.data[i][lead_col];
                            for (int j = 0; j < mat_copy.cols; j++) {
                                mat_copy.data[i][j] -= factor * mat_copy.data[lead_row][j];
                            }
                            right_copy[i] -= factor * right_copy[lead_row];
                        }
                    }

                    // Обновляем целевую функцию
                    if (lead_col < func.size()) {
                        double factor = func[lead_col];
                        for (int j = 0; j < mat_copy.cols; j++) {
                            if (j < func.size()) {
                                func[j] -= factor * mat_copy.data[lead_row][j];
                            }
                        }
                        if (mat_copy.cols < func.size()) {
                            func[mat_copy.cols] -= factor * right_copy[lead_row];
                        }
                    }
                }

                if (v) method->printData(mat_copy, operators, func, right_copy, positive_coefs, function_constant);
            }

            iterator++;

            // Проверка оптимальности
            for (int i = 0; i < func.size() - 1; i++) {
                if (i < func.size() - 1 && func[i] > 1e-6) {
                    checkmark = 0;
                    break;
                }
            }
        }

        // Вычисление оптимального значения
        double optimal_value = 0.0;
        if (func.size() > 0) {
            optimal_value = func[func.size() - 1] - function_constant;
            if (taskType == "max") {
                optimal_value = -optimal_value;
            }
        }

        std::cout << "Optimal result: " << std::fixed << std::setprecision(2) << optimal_value << std::endl;

        // Получение решения
        std::vector<double> solution;
        if (mat_copy.cols > 0) {
            solution.resize(mat_copy.cols, 0.0);
            for (int i = 0; i < basis.size() && i < right_copy.size(); i++) {
                if (basis[i] >= 0 && basis[i] < mat_copy.cols) {
                    solution[basis[i]] = right_copy[i];
                }
            }
        }

        // Восстановление исходных переменных
        final_solution.clear();
        for (int i = 0; i < original_var_count; i++) {
            final_solution.push_back(0.0);
        }

        for (int i = 0; i < original_var_count; i++) {
            bool is_expanded = false;

            // Проверяем, является ли переменная результатом разложения
            for (const auto& exp : expanded_vars_copy) {
                if (exp.first == i) {
                    // Переменная без ограничений
                    if (exp.first < solution.size() && exp.second < solution.size()) {
                        final_solution[i] = solution[exp.first] - solution[exp.second];
                    }
                    is_expanded = true;
                    break;
                }
            }

            if (!is_expanded && i < solution.size()) {
                // Обычная переменная
                final_solution[i] = solution[i];
            }
        }

        // Вывод результата
        std::cout << "Vector of optimal results: (";
        for (int i = 0; i < final_solution.size(); i++) {
            if (i > 0) std::cout << ",";
            std::cout << std::fixed << std::setprecision(2) << final_solution[i];
        }
        std::cout << ")" << std::endl;

    }
    catch (const std::exception& e) {
        std::cerr << "Exception in Solve: " << e.what() << std::endl;
 
        if (!final_solution.empty()) {
            std::cout << "Partial solution: (";
            for (int i = 0; i < final_solution.size(); i++) {
                if (i > 0) std::cout << ",";
                std::cout << std::fixed << std::setprecision(2) << final_solution[i];
            }
            std::cout << ")" << std::endl;
        }
        throw;
    }

    if (!isDouble) {
        std::cout << "Finished solving canonical LP task\n"
            << "==========================================================================\n\n\n"
            << std::endl;
    }
    else {
        std::cout << "Finished solving double LP task\n"
            << "=========================================================================\n\n\n"
            << std::endl;
    }
}