using System;
using System.Globalization;

class Program
{
    static double[] JacobiStep(double[,] A, double[] b, double[] x)
    {
        int n = b.Length;
        double[] next = new double[n];
        for (int i = 0; i < n; i++)
        {
            double s = 0;
            for (int j = 0; j < n; j++)
                if (j != i) s += A[i, j] * x[j]; // читаем строго старые
            next[i] = (b[i] - s) / A[i, i];
        }
        return next;
    }

    static (double[] x, int steps) Jacobi(double[,] A, double[] b,
        double eps, int maxSteps = 100, bool printSteps = false)
    {
        int n = b.Length;
        double[] x = new double[n]; // старт (0; 0; ...; 0)
        for (int k = 1; k <= maxSteps; k++)
        {
            double[] next = JacobiStep(A, b, x);
            double d = 0;
            for (int i = 0; i < n; i++)
                d = Math.Max(d, Math.Abs(next[i] - x[i]));
            x = next;
            if (printSteps)
            {
                string coords = n == 3
                    ? $"{x[0],10:F5} {x[1],10:F5} {x[2],10:F5}"
                    : $"{x[0],10:F5} {x[1],10:F5}";
                Console.WriteLine($"{k,2}  {coords}  d = {d:E1}");
            }
            if (d < eps) return (x, k);
        }
        return (x, -1); // не сошлось за лимит — сигнал разлёта
    }

    static void Main()
    {
        CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
        double eps = 1e-6;

        // === 1. Прогон рабочей системы ===
        Console.WriteLine("=== 1. Рабочая система (метод Якоби, eps = 1e-6) ===");
        double[,] A1 = {
            { 10, 1, 2 },
            {  2, 10, 1 },
            {  1, 2, 10 }
        };
        double[] b1 = { 18, 25, 35 };

        var (x1, steps1) = Jacobi(A1, b1, eps, 100, printSteps: true);
        Console.WriteLine($"Ответ: ({x1[0]:F5}; {x1[1]:F5}; {x1[2]:F5}), шагов: {steps1}\n");

        // === 2. Цена точности ===
        Console.WriteLine("=== 2. Цена точности на рабочей системе ===");
        double[] epsilons = { 1e-2, 1e-4, 1e-6 };
        foreach (double e in epsilons)
        {
            var (_, s) = Jacobi(A1, b1, e);
            Console.WriteLine($"eps = {e:E0}: {s} шагов");
        }
        Console.WriteLine();
        /*
         * Комментарий к цене точности:
         * При переходе от 1e-2 к 1e-4 и к 1e-6 число итераций растёт линейно: 6 -> 10 -> 14
         * (на каждые два порядка точности добавляется 4 шага, то есть объём работы растёт
         * примерно в 1.67 раза при переходе 6->10 и в 1.4 раза при 10->14).
         * Это точно согласуется с тем, что амплитуда ошибки падает примерно в 3 раза за шаг:
         * 3^4 = 81 ≈ 100, поэтому 4 итерации уменьшают ошибку примерно в 100 раз (на два порядка).
         */

        // === 3. Разлёт: переставленная система ===
        Console.WriteLine("=== 3. Разлёт: переставленная система (лимит 10 шагов) ===");
        double[,] ATrap = {
            { 1, 3 },
            { 5, 1 }
        };
        double[] bTrap = { 14, 14 };

        var (_, trapSteps) = Jacobi(ATrap, bTrap, eps, maxSteps: 10, printSteps: true);
        Console.WriteLine($"Результат: steps = {trapSteps} (метод разошёлся)\n");
        /*
         * Комментарий к разлёту:
         * Из-за перестановки строк на главной диагонали оказались единицы (A[0,0]=1, A[1,1]=1),
         * а внедиагональные коэффициенты стали больше диагональных: |1| < |3| и |1| < |5|.
         * Условие диагонального преобладания сломано, поэтому на каждом шаге ошибка умножается
         * на коэффициенты 3 и 5 и система стремительно расходится.
         */

        // === 4. Своя система 3x3 с диагональным преобладанием ===
        // Заданное целое решение: x = 2, y = -1, z = 3
        Console.WriteLine("=== 4. Своя система 3x3 (точное решение: 2; -1; 3) ===");
        double[,] AOwn = {
            { 10,  1, -1 },
            {  2, 10,  1 },
            {  1, -2, 10 }
        };
        double[] bOwn = { 16, -3, 34 };

        var (xOwn, stepsOwn) = Jacobi(AOwn, bOwn, eps, 100, printSteps: true);
        Console.WriteLine($"Ответ: ({xOwn[0]:F5}; {xOwn[1]:F5}; {xOwn[2]:F5}), шагов: {stepsOwn}");

        // Проверка подстановкой во все три уравнения
        Console.WriteLine("Проверка подстановкой (Ax - b):");
        for (int i = 0; i < 3; i++)
        {
            double lhs = AOwn[i, 0] * xOwn[0] + AOwn[i, 1] * xOwn[1] + AOwn[i, 2] * xOwn[2];
            Console.WriteLine($"   Уравнение {i + 1}: {lhs:F6} (правая часть {bOwn[i]}), невязка = {lhs - bOwn[i]:E2}");
        }
    }
}
