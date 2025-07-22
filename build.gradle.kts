plugins {
    kotlin("jvm") version "2.1.0"
}

group = "com.github.hoshikurama"
version = "1.0-SNAPSHOT"

repositories {
    mavenCentral()
    maven("https://repo.kotlin.link")
}

dependencies {
    testImplementation(kotlin("test"))
    implementation("space.kscience:kmath-core:0.4.1")
    implementation("org.nd4j:nd4j-native-platform:1.0.0-M2.1")
    // These are required by ND4J since I'm on an Apple Silicon Mac
    implementation("org.nd4j:nd4j-native:1.0.0-M2.1:macosx-arm64")
    implementation("org.bytedeco:openblas:0.3.21-1.5.8:macosx-arm64")
}

tasks.test {
    useJUnitPlatform()
}
kotlin {
    jvmToolchain(21)
}