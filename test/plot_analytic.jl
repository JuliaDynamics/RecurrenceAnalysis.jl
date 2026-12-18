using RecurrenceAnalysis, SparseArrays, Test

@testset "Recurrence point coordinates" begin
    R = sparse([2, 1, 2], [1, 2, 3], trues(3), 2, 3)
    @test coordinates(R) == ([1, 2, 3], [2, 1, 2])
end

@testset "Recurrence plot grayscale" begin
    R = sparse([2, 1, 2], [1, 2, 3], trues(3), 2, 3)
    @test grayscale(R) == [1.0 0.0; 0.0 1.0; 1.0 0.0]
    @test grayscale(R, (UInt8(0), UInt8(255))) ==
          UInt8[255 0; 0 255; 255 0]
end

@testset "Text recurrence plot" begin
    R = RecurrenceMatrix(1:17, 1) # Recurrences satisfy |i - j| <= 1.
    buffer = IOBuffer()
    io = IOContext(buffer, :displaysize => (24, 80), :color => false)
    # Keep all points inside fixed limits so older UnicodePlots versions agree.
    limits = [0, 20]
    # Each Braille cell is 2 by 4 dots, giving a square 16 by 16 dot canvas.
    plot = recurrenceplot(io, R; ascii = false, width = 8, height = 4,
                          xlim = limits, ylim = limits)
    show(io, MIME"text/plain"(), plot)
    rendered = String(take!(buffer))
    @test occursin(summary(R), rendered)

    # Compare only the canvas rows, with dots marking blank Braille cells.
    braille_rows = eachmatch(Regex("[\u2800-\u28ff]+"), rendered)
    rows = [replace(row.match, '\u2800' => '.') for row in braille_rows]
    @test rows == [
        "......⣤.",
        "....⣴⠟⠁.",
        "..⣴⠟⠁...",
        "⣴⠟⠁.....",
    ]
end
